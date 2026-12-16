"""Prepare and directly fit bounded human Pan-UKB / GTEx / ENCODE control inputs.
Usage: python phm_original_compare.py SOURCE_DIR NEW_WORK_DIR /path/to/fgwas_hm
SOURCE_DIR holds the fixed chr22 source slice, tissue lookup, chain and two regional
UCSC track JSON responses specified in ORIGINAL.md. No data are uploaded.
"""
import argparse
import bisect
import csv
import gzip
import json
import math
import subprocess
from pathlib import Path

def reference_blocks(chain_path):
    blocks = []
    active = False
    with gzip.open(chain_path, "rt") as chain:
        for line in chain:
            record = line.split()
            if not record:
                continue
            if record[0] == "chain":
                active = (record[2] == record[7] == "chr22" and record[4] == record[9] == "+"
                          and int(record[5]) <= 35500000 and int(record[6]) >= 36500000)
                if active:
                    old, new = int(record[5]), int(record[10])
                continue
            if active:
                width = int(record[0])
                if old <= 36500000 and old + width >= 35500000:
                    blocks.append((old, old + width, new - old))
                if len(record) == 3:
                    old += width + int(record[1])
                    new += width + int(record[2])
    blocks.sort()
    assert all(b[0] >= a[1] for a, b in zip(blocks, blocks[1:]))
    return blocks

def prepare(source, work):
    blocks = reference_blocks(source / "hg19ToHg38.over.chain.gz")
    bounds = [b[0] for b in blocks]
    genes = json.loads((source / "gtex-genes-control.json").read_text())["gtexGeneV8"]
    with gzip.open(source / "ENCFF666UUK.bed.gz", "rt") as stream:
        peaks = sorted((int(row[1]), int(row[2])) for row in csv.reader(stream, delimiter="\t") if row[0] == "chr22")
    # Merge overlapping intervals so every member peak contributes to presence/absence.
    merged = []
    for start, end in peaks:
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    peak_starts = [a for a, _ in merged]
    with gzip.open(source / "gtex-tissues.tsv.gz", "rt") as f:
        index = next(int(r[0]) for r in csv.reader(f,delimiter="\t") if r[1] == "muscleSkeletal")
    tss = {}
    expr = {}
    for gene in genes:
        g = gene["geneId"]
        assert g not in tss
        tss[g] = gene["chromStart"] if gene["strand"] == "+" else gene["chromEnd"] - 1
        x = [math.log1p(float(v)) for v in gene["expScores"].rstrip(",").split(",")]
        assert len(x) == gene["expCount"] == 54
        expr[g] = (x[index], sum(x)/len(x))
    rows = {g: [] for g in sorted(expr)}
    with (source / "height.hg19.chr22.tsv").open() as f:
        names = (source / "height-header.tsv").read_text().strip().split("\t")
        for row in csv.DictReader(f, delimiter="\t", fieldnames=names):
            old = int(row["pos"])-1
            i = bisect.bisect_right(bounds, old)-1
            if (i<0 or old>=blocks[i][1] or row["beta_EUR"] == "NA" or row["se_EUR"] == "NA"
                    or row["low_confidence_EUR"] != "false" or len(row["ref"])!=1 or len(row["alt"])!=1):
                continue
            beta, se = float(row["beta_EUR"]), float(row["se_EUR"])
            if se <= 0 or row["ref"] == row["alt"]:
                continue
            pos = old+blocks[i][2]
            j = bisect.bisect_right(peak_starts,pos)-1
            peak = int(j>=0 and pos<merged[j][1])
            v = se*se
            prior = 0.04
            log_bf = 0.5*(math.log(v/(v+prior)) + (beta/se)**2 * prior/(v+prior))
            variant = ":".join(row[k] for k in ("chr","pos","ref","alt"))
            for g, center in tss.items():
                dist = abs(pos-center)
                if dist<=25000:
                    rows[g].append((variant,log_bf,-dist/10000.,peak))
    ids = {g:i for i,g in enumerate(rows,1)}
    with (work/"features.tsv").open("w") as f, gzip.open(work/"direct-features.gz","wt") as raw:
        f.write("feature\tmuscle\tbaseline\n")
        for g, i in ids.items():
            selected,baseline=expr[g]
            f.write(f"{g}\t{selected!r}\t{baseline!r}\n")
            raw.write(f"{i}\t0\t{selected!r}\t{baseline!r}\n")
    overlaps = 0
    with (work/"associations.tsv").open("w") as f, gzip.open(work/"direct-sites.gz","wt") as raw:
        f.write("feature\tvariant\tlog_bf\tlog_prior\tmuscle_atac\n")
        for g, records in rows.items():
            for variant,b,off,hit in records:
                f.write(f"{g}\t{variant}\t{b!r}\t{off!r}\t{hit}\n")
                raw.write(f"{ids[g]}\t{b!r}\t{off!r}\t{hit}\n")
                overlaps+=hit
    return {"features":len(ids),"fitted_features":sum(bool(r) for r in rows.values()),
            "associations":sum(map(len,rows.values())),"accessible_associations":overlaps}

def check_packaged(jar, hm, work, label):
    result = work / ("packaged-" + label)
    command = ["java", "-jar", str(jar), "phm", "enrich-original",
               "--associations", str(work/"associations.tsv"), "--features", str(work/"features.tsv"),
               "--cell-type", "muscle", "--executable", str(hm), "--out", str(result),
               "--no-config", "--no-log"]
    if label == "joint":
        command.extend(["--atac-column", "muscle_atac"])
    subprocess.run(command, check=True)
    direct = work / ("direct-" + label)
    for name in ["feature_level.bin", "Pi1.bin", "variant_level.bin", "log.txt"]:
        if (direct/name).read_bytes() != (result/"original"/name).read_bytes():
            raise ValueError(f"Direct and packaged {label} differ in {name}")
    r_code = """
        p <- readBin(commandArgs(TRUE)[1L], "double", 12L)
        h <- solve(matrix(p[4:12], 3))
        effect <- p[2]
        se <- sqrt(h[2, 2])
        print_vals <- c(effect, se, effect - 1.96*se, effect + 1.96*se,
                        pchisq((effect/se)^2, 1L, lower.tail=FALSE))
        cat(format(print_vals, digits=17, scientific=TRUE), sep="\\n")
    """
    direct_values = subprocess.check_output(["Rscript", "--vanilla", "-e", r_code,
                                             str(direct/"feature_level.bin")], text=True)
    with (result/"enrichment.tsv").open() as f:
        enrichment = next(csv.DictReader(f, delimiter="\t"))
    names = ["log_or", "se", "ci_lower", "ci_upper", "p_value"]
    errors = [abs(float(enrichment[k]) - float(v)) for k, v in zip(names, direct_values.split(), strict=True)]
    if max(errors) > 1e-11:
        raise ValueError("Wald summaries differ from direct R")
    return max(errors)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("source",type=Path)
    p.add_argument("output",type=Path)
    p.add_argument("hm",type=Path)
    p.add_argument("--jar", type=Path, help="Also check the packaged numerical and raw outputs")
    a=p.parse_args()
    a.output.mkdir()
    stats=prepare(a.source,a.output)
    for label, snp_cols in [("expression","I,B,O,S"),("joint","I,B,O,C2")]:
        cmd=[str(a.hm),"-v","--ab-feature-level","1.0","100.0","-r",str(stats["associations"]),
             "-f",str(stats["features"]),"-o",str(a.output/f"direct-{label}"),"-i",
             str(a.output/"direct-sites.gz"),"-c",snp_cols,"-j",str(a.output/"direct-features.gz"),
             "-d","S,S,N0,N0"]
        with (a.output/f"direct-{label}.log").open("wb") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        if a.jar:
            stats[label + "_maximum_wald_difference"] = check_packaged(a.jar,a.hm,a.output,label)
    print(json.dumps(stats))

if __name__=="__main__":
    main()
