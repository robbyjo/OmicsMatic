#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Recheck P223 support, seqinr summaries and a coordinate round trip without cohort reads."""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(p):
    with p.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def run(args, w, dest, *options, rc=0):
    job = w / dest
    call = [args.java, "-XX:ActiveProcessorCount=2", "-Xmx2g", "-jar", args.jar, "seqinr",
            *options, "--out", job, "--no-config"]
    p = subprocess.run(call, cwd=w, capture_output=True)
    if p.returncode == 3 and rc != 3:
        raise FileNotFoundError(p.stderr.decode(errors="replace")[-360:])
    require(p.returncode == rc, dest + " " + p.stderr.decode(errors="replace")[-450:])
    state = json.loads((job / "analysis-status.json").read_text())
    require(state == dict(status={0:"completed", 2:"failed", 3:"skipped"}[rc], exit_code=rc), dest + " status")
    if rc:
        marker = {2:"FAIL2", 3:"SKIP3"}[rc]
        require(marker in (job / "WARNINGS.md").read_text() and marker.encode() in p.stderr, dest + " warning")
        require(not list(job.glob("*.tsv")), "Failed analysis published a table")
    return job


def subset(source, selected, ids):
    # Only select exact names. Original seqinr performs the numerical operations.
    available, seen = {}, set()
    stems = {x.partition(".")[0] for x in ids}
    count = 0
    with gzip.open(source, "rt", encoding="ascii") as f, selected.open("x", encoding="ascii") as g:
        take = False
        for line in f:
            if line.startswith(">"):
                count += 1
                key = line[1:].split("|", 1)[0]
                stem = key.partition(".")[0]
                if stem in stems:
                    available.setdefault(stem, set()).add(key)
                take = key in ids
                if take:
                    require(key not in seen, "Repeated transcript in reference")
                    seen.add(key)
            if take:
                g.write(line)
    return count, available


def composition(args, w, label, fasta, idsfile, names="gencode"):
    ids = [a["transcript"] for a in rows(idsfile)]
    if names == "gencode":
        selected = w / (label + ".fa")
        n, available = subset(fasta, selected, set(ids))
    else:
        selected, available, n = fasta, {}, len(ids)
    ref = w / (label + ".tsv")
    p = subprocess.run([args.rscript, "--vanilla", HERE / "reference.R", selected, ref], cwd=w)
    if p.returncode == 3:
        raise FileNotFoundError("Restore seqinr 4.2-36 in R_LIBS_USER or skip")
    p.check_returncode()
    original = {r["transcript"]:r for r in rows(ref)}
    dest = run(args, w, label, "analyze", "--ids", idsfile, "--fasta", fasta, "--names", names)
    table = dest / "transcripts.tsv"
    actual = rows(table)
    require([v["transcript"] for v in actual] == ids, "Transcript order differs")
    mismatched, absent = [], []
    error = 0.
    for r in actual:
        key = r["transcript"]
        versions = available.get(key.partition(".")[0], set()) - {key}
        require(r["other_versions"] == (",".join(sorted(versions)) or "."), "Alternate versions differ")
        numeric = ["length","called","other","gc","gc_exact","gc1","gc2","gc3"]
        if key not in original:
            require(r["status"] == ("VERSION_MISMATCH" if versions else "MISSING"), "Unresolved ID status")
            require(all(r[k]=="NA" for k in numeric), "Unresolved transcript has numbers")
            (mismatched if versions else absent).append(key)
            continue
        a = original[key]
        require(r["status"]=="EXACT" and int(r["length"])==int(a["length"]), "Length or ID differs")
        require(int(r["length"])==int(r["called"])+int(r["other"]), "Composition denominator differs")
        for k in numeric[3:]:
            if a[k]=="NA":
                require(r[k]=="NA", "Undefined reference GC must remain missing")
            else:
                delta = abs(float(r[k])-float(a[k]))
                require(delta <= 2e-14, "Composition differs in " + k)
                error = max(error, delta)
    return dict(records=n, requested=len(ids), exact=len(original), version_mismatches=mismatched,
                missing=absent, max_abs_error=error, table_sha256=sha(table), reference_sha256=sha(ref))


def support(args, w, study):
    observed = rows(study / "measurements.tsv")
    reported = rows(study / "expected.tsv")
    dest = run(args, w, "measured", "support", "--measurements", study / "measurements.tsv")
    result = rows(dest / "support.tsv")
    tally = {}
    for a, b in zip(reported, result, strict=True):
        require(all(a[k]==b[k] for k in ("cohort","gene","transcript","supported")), "Published support differs")
        values = [int(r["reads"]) for r in observed if r["cohort"]==a["cohort"] and r["transcript"]==a["transcript"]]
        k = sum(x > 7 for x in values)
        require(int(a["n"])==int(b["n"])==len(values), "Denominator differs")
        require(float(a["median"])==float(b["median"])==statistics.median(values), "Median differs")
        require(k==int(b["covered"]) and math.isclose(k/len(values),float(b["fraction"]),abs_tol=1e-14), "Read coverage differs")
        require(b["supported"]==("Yes" if 4*k>=3*len(values) else "No"), "Inclusive boundary differs")
        require(b["strict_supported"]==("Yes" if 4*k>3*len(values) else "No"), "Strict boundary differs")
        g = tally.setdefault(a["cohort"], dict(transcripts=0, junctions=0, supported=0, strict=0))
        g["transcripts"] += 1
        g["junctions"] += len(values)
        g["supported"] += b["supported"]=="Yes"
        g["strict"] += b["strict_supported"]=="Yes"
    group = [a for a in result if a["cohort"]=="S11" and a["gene"]!="IL1RN"]
    require(len(group)==20 and sum(a["strict_supported"]=="Yes" for a in group)==17, "Check the S11 control")
    require(len(observed)==690 and len(result)==51 and tally["S21"]["supported"]==27, "Check workbook scope")
    return dict(tables=tally, without_S11_control=dict(transcripts=20, strict_supported=17),
                rows=len(result), junctions=len(observed), sha256=sha(dest/"support.tsv"))


def mapping(args, w, study, gtf):
    # Build a deterministic numerical control. Published JC ordinals do not imply coordinates.
    ids = [r["transcript"] for r in rows(study / "ids.tsv")]
    counts = {r["transcript"]:int(r["n"]) for r in rows(study / "expected.tsv")}
    exons = {k:[] for k in ids}
    with gzip.open(gtf, "rt", encoding="utf-8") as f:
        for line in f:
            if "\texon\t" not in line:
                continue
            k = re.search(r'\btranscript_id "([^"]+)"', line)
            if k is None or k[1] not in exons:
                continue
            x = line.split("\t")
            gene = re.search(r'\bgene_name "([^"]+)"', line)[1]
            exons[k[1]].append((int(x[3]), int(x[4]), x[0], x[6], gene))
    mismatch, truth, values = {}, [], {}
    for key in ids:
        group = sorted(exons[key])
        require(len(group)>1, "Unexpected single-exon or absent transcript " + key)
        if len(group)-1 != counts[key]:
            mismatch[key] = dict(gtf=len(group)-1, workbook=counts[key])
        pairs = list(zip(group, group[1:]))
        if group[0][3] == "-":
            pairs.reverse()
        for ordinal, (a, b) in enumerate(pairs, 1):
            require(a[2:]==b[2:], "Inconsistent exon labels")
            site = (a[2],a[1],b[0],a[3])
            value = values.setdefault(site, (13*len(values)+4)%37)
            truth.append((key,ordinal,a[4],*site,value))
    counts_path = w / "control.jcounts"
    header = "PrimaryGene SecondaryGenes Site1_chr Site1_location Site1_strand Site2_chr Site2_location Site2_strand other.bam test.bam"
    with counts_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        for (chrom, left, right, strand), n in reversed(list(values.items())):
            writer.writerow(["NA","NA",chrom,left,strand,chrom,right,strand,10000,n])
    cmd = ["junctions","--ids",study/"ids.tsv","--counts",counts_path,"--gtf",gtf,"--cohort","control"]
    dest = run(args, w, "mapped", *cmd, "--sample", "test.bam")
    mapped = rows(dest/"mapping.tsv")
    observed = rows(dest/"measurements.tsv")
    for expected, a, m in zip(truth, mapped, observed, strict=True):
        got = (a["transcript"],int(a["junction"]),a["gene"],a["chromosome"],int(a["left_exon_end"]),
               int(a["right_exon_start"]),a["strand"],int(a["reads"]))
        require(got==expected and a["sample"]=="test.bam", "Coordinate control differs")
        require(all(a[k]==v for k,v in m.items()), "Mapped count differs")
    for key, row in zip(ids, rows(dest/"support.tsv"), strict=True):
        reads = [r[-1] for r in truth if r[0]==key]
        require(row["transcript"]==key and int(row["n"])==len(reads)
                and statistics.median(reads)==float(row["median"])
                and sum(v>=8 for v in reads)==int(row["covered"]), "Mapped support differs")
    return dict(transcripts=len(ids), junctions=len(truth), unique_sites=len(values),
                reverse=sum(a["strand"]=="-" for a in mapped), annotation_count_differences=mismatch,
                mapping_sha256=sha(dest/"mapping.tsv"), support_sha256=sha(dest/"support.tsv"))


def verify(args, w):
    pin = json.loads((HERE/"sources.json").read_text())["files"]
    for name, info in pin.items():
        if name in ("mmc2.xlsx", "gencode.v26.annotation.gtf.gz") or name.endswith(".fa.gz"):
            path = args.inputs / name
            require(path.stat().st_size==info["bytes"] and sha(path)==info["sha256"], "Checksum mismatch for " + name)
    study = w/"study"
    subprocess.run([sys.executable, "-I", "-B", HERE/"extract.py", "--workbook",
                    args.inputs/"mmc2.xlsx", "--out", study], check=True)
    report = dict(jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                  package="seqinr 4.2-36", workbook=support(args, w, study))
    for version in ("v26", "v45"):
        report[version] = composition(args, w, version, args.inputs/("gencode."+version+".transcripts.fa.gz"),
                                      study/"ids.tsv")
    require(report["v26"]["exact"]==51 and report["v45"]["exact"]==16, "ID match count differs")
    control = w/"alphabet.fa"
    control.write_text(">symbols numerical control\nACCGmkryvhdbN\n;ignored\n>unknown\nNNN\n>strong\nSwN\n")
    ids = w/"alphabet-ids.tsv"
    ids.write_text("transcript\nsymbols\nunknown\nstrong\n")
    report["alphabet"] = composition(args, w, "alphabet", control, ids, "seqinr")
    report["coordinate_control"] = mapping(args, w, study, args.inputs/"gencode.v26.annotation.gtf.gz")
    report["status"] = "PASS"
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    for name in ("inputs","jar","out"):
        parser.add_argument("--"+name, type=Path, required=True)
    args = parser.parse_args()
    os.umask(0o077)
    try:
        require(not os.path.lexists(args.out), "Choose a fresh --out")
        args.jar = args.jar.resolve(strict=True)
        args.inputs = args.inputs.resolve(strict=True)
        with tempfile.TemporaryDirectory() as tmp:
            result = verify(args, Path(tmp))
        with args.out.open("x", encoding="utf-8") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
    except (PermissionError,FileNotFoundError) as exc:
        print("SKIP3. Restore the original inputs, permissions and runtimes or skip.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError,KeyError,IndexError,TypeError,EOFError,OSError,subprocess.CalledProcessError) as exc:
        print("FAIL2. Check input hashes, dependencies and reported differences.", exc, file=sys.stderr)
        sys.exit(2)
