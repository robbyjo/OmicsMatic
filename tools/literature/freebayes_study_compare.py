"""Compare genuine GM12878 FreeBayes calls, observed study counts and packaged outputs."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import subprocess

BANK = ["ENCFF981FXV", "ENCFF962FMH", "ENCFF440GRZ", "GM12878-merged"]


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def calls(path):
    rows = {}
    for line in path.open():
        if line.startswith("#"):
            continue
        chrom, position, _, ref, alt, _, _, info, form, sample = line.rstrip().split("\t")
        fields = dict(zip(form.split(":"), sample.split(":")))
        meta = dict(item.split("=", 1) for item in info.split(";") if "=" in item)
        key = (chrom, int(position), ref, alt)
        if key in rows:
            raise ValueError("Duplicate variant")
        rows[key] = {"RO": int(fields["RO"]), "AO": int(fields["AO"]), "DP": int(fields["DP"]), "GT": fields["GT"],
                     **{label: int(meta[label]) for label in ("SRF", "SRR", "SAF", "SAR")}}
    return rows


def corr(x, y):
    return statistics.correlation(x, y) if len(x) >= 2 and len(set(x)) > 1 and len(set(y)) > 1 else None


def counts_match(ref, measured):
    keys = sorted(ref)
    if keys != sorted(measured):
        raise ValueError("Variant identity mismatch")
    a = [(ref[k]["RO"], ref[k]["AO"]) for k in keys]
    b = [(measured[k]["RO"], measured[k]["AO"]) for k in keys]
    t1 = [r + a1 for r, a1 in a]
    t2 = [r + a2 for r, a2 in b]
    frac = [(ax / sx, ay / sy) for (_, ax), (_, ay), sx, sy in zip(a, b, t1, t2) if sx and sy]
    return {"targets": len(keys), "exact_RO_AO_pairs": sum(x == y for x, y in zip(a, b)),
            "reference_total_RO_AO": sum(t1), "compared_total_RO_AO": sum(t2),
            "depth_pearson": corr(t1, t2), "RO_pearson": corr([r for r, _ in a], [r for r, _ in b]),
            "AO_pearson": corr([z for _, z in a], [z for _, z in b]),
            "paired_nonzero_depths": len(frac), "alt_fraction_pearson": corr([v[0] for v in frac], [v[1] for v in frac]),
            "mean_absolute_alt_fraction_difference": statistics.fmean(abs(x-y) for x, y in frac) if frac else None,
            "mean_absolute_depth_difference": statistics.fmean(abs(x-y) for x, y in zip(t1, t2))}


def run(args):
    s = args.stage.resolve()
    if args.route == "original" and args.exe is None:
        raise ValueError("Specify the authenticated upstream executable")
    for name in BANK:
        d = s / ("P139-" + args.route) / name
        d.parent.mkdir(exist_ok=True)
        if d.exists():
            raise FileExistsError(d)
        ref, panel, bam = s/"P139-genome/chr1.fa", s/"P139-panel/phased.vcf", s/"P139-reference"/(name+".bam")
        if args.route == "original":
            tail = ["call-original", "--reference", str(ref), "--bam", str(bam),
                    "--runtime-version", "1.3.4", "--executable", str(args.exe.resolve()),
                    "--targets", str(s/"P139-panel/sites.bed"), "--variant-input", str(panel)+".gz",
                    "--report-monomorphic", "--only-use-input-alleles", "--min-alternate-fraction", "0"]
        elif args.route == "native":
            tail = ["observations", "--reference", str(ref), "--bam", str(bam), "--variants", str(panel)]
        else:
            mode = args.route.removeprefix("alleles-")
            tail = ["allele-table", "--vcf", str(s/"P139-direct"/name/"calls.vcf"), "--panel", str(panel),
                    "--panel-sample", "HG001", "--heterozygous", mode]
        cmd = ["java", "-Xmx4g", "-jar", str(args.jar.resolve()), "freebayes", *tail, "--out", str(d), "--no-log", "--no-config"]
        d.with_suffix(".request.json").write_text(json.dumps(cmd, indent=2) + "\n")
        with d.with_suffix(".log").open("wb") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=d.parent, check=True)


def table(path, upper):
    with path.open() as f:
        rows = {}
        for row in csv.DictReader(f, delimiter="\t"):
            labels = ["CHROM", "POS", "REF", "ALT"] if upper else ["chrom", "pos", "ref", "alt"]
            c,p,r,a = (row[v] for v in labels)
            key = (c, int(p), r, a)
            if key in rows:
                raise ValueError("Multi-sample or duplicate result")
            rows[key] = row
        return rows


def grade(args):
    s = args.stage
    study = {}
    with (s/"P139-panel/study.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            study[(r["chrom"], int(r["hg38_pos"]), r["ref"], r["alt"])] = {
                "RO": int(r["published_ro"]), "AO": int(r["published_ao"]), "GT": r["published_phase"]}
    result = {"paper": "P139", "scope": "Matched public GM12878 regional data on GRCh38",
              "released_targets": len(study), "datasets": {}}
    if args.jar is not None:
        result["validation_jar_sha256"] = sha(args.jar)
    all_calls = {}
    for name in BANK:
        direct = s/"P139-direct"/name/"calls.vcf"
        data = calls(direct)
        all_calls[name] = data
        het = {k for k,v in data.items() if v["GT"] in ("0/1", "1/0", "0|1", "1|0")}
        row = {"source_vcf_sha256": sha(direct), "het_caller": len(het),
               "published_vs_direct_all": counts_match(study, data),
               "published_vs_direct_call_het": counts_match({k: study[k] for k in het}, {k: data[k] for k in het})}
        if args.jar is not None:
            adapter = calls(s/"P139-original"/name/"calls.vcf")
            native = table(s/"P139-native"/name/"observations.tsv", False)
            if set(data) != set(adapter) or set(data) != set(native):
                raise ValueError("Packaged locus keys differ from the source")
            row["adapter_exact_GT_DP_RO_AO_and_strands"] = sum(adapter[k] == v for k,v in data.items())
            row["native_exact_RO_AO"] = sum(all(int(native[k][x]) == v[x] for x in ("RO","AO")) for k,v in data.items())
            row["native_exact_strand_counts"] = sum(all(int(native[k][x]) == v[x] for x in ("SRF","SRR","SAF","SAR"))
                                                   for k,v in data.items())
            row["native_status_counts"] = {label: sum(r["status"] == label for r in native.values())
                                           for label in sorted({r["status"] for r in native.values()})}
            for mode in ("panel", "call"):
                projected = table(s/("P139-alleles-"+mode)/name/"allele-table.tsv", True)
                expected = het if mode == "call" else set(study)
                if expected != set(projected):
                    raise ValueError(f"{mode}-defined heterozygous loci differ")
                row["allele_table_" + mode + "_exact"] = sum(
                    r["GT"] == data[k]["GT"] and r["panel_GT"] == study[k]["GT"] and
                    all(int(r[x]) == data[k][x] for x in ("RO","AO","DP")) for k,r in projected.items())
        result["datasets"][name] = row
    pooled = all_calls[BANK[-1]]
    result["merged_count_additivity"] = {"targets": len(pooled),
        "RO_AO_equal_sum_of_three_replicates": sum(all(sum(all_calls[name][k][q] for name in BANK[:3]) == v[q]
                                                   for q in ("RO","AO")) for k,v in pooled.items())}
    args.out.write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    r = sub.add_parser("run")
    r.add_argument("--route", choices=["original","native","alleles-panel","alleles-call"], required=True)
    r.add_argument("--exe", type=Path)
    r.add_argument("--jar", type=Path, required=True)
    g = sub.add_parser("grade")
    g.add_argument("--jar", type=Path)
    g.add_argument("--out", type=Path, required=True)
    for a in (r,g):
        a.add_argument("--stage", type=Path, required=True)
    args = p.parse_args()
    run(args) if args.command == "run" else grade(args)


if __name__ == "__main__":
    main()
