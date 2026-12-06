#!/usr/bin/env python3
"""Compare every retained original GWAS benchmark result to a packaged OmicsMatic CLI."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

METHOD = "scE2G_multiome"
SAMPLE = "PBMC_17_B"
TEXT = {"trait", "method", "biosample", "group", "biosampleGroup", "traitGroup", "intersectPoPS"}


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as f:
        return list(csv.DictReader(f, delimiter="\t"))


def write(path, rows):
    with path.open("x", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def row_key(row, keys):
    return tuple(format(float(row[k]), ".12g") if k == "threshold" else row[k] for k in keys)


def number(s):
    return float("nan") if s in ("", "NA", "NaN", "nan") else float(s)


def comparison(expected, rows, keys, original, native):
    if not expected or not rows:
        raise ValueError("An original or packaged table was empty")
    original_fields = list(expected[0])
    result = {"source_rows": len(expected), "packaged_rows": len(rows),
              "original_table_sha256": sha(original), "packaged_table_sha256": sha(native),
              "column_names_and_order_equal": list(rows[0]) == original_fields,
              "keys": keys, "fields": original_fields}
    x = {row_key(r, keys): r for r in expected}
    y = {row_key(r, keys): r for r in rows}
    errors = []
    if not result["column_names_and_order_equal"]:
        errors.append("Column names or order changed")
    if set(x) != set(y) or len(x) != len(expected) or len(y) != len(rows):
        errors.append("Missing, additional, or repeated result keys")
    mismatches = {}
    checked, max_abs, max_rel = 0, 0, 0
    for key in x.keys() & y.keys():
        for name in original_fields:
            if name not in y[key]:
                continue
            a, b = x[key][name], y[key][name]
            if name in TEXT:
                ok = a.lower() == b.lower() if name in {"group", "biosampleGroup", "traitGroup", "intersectPoPS"} else a == b
            else:
                checked += 1
                n, m = number(a), number(b)
                if math.isfinite(n) and math.isfinite(m):
                    delta = abs(n-m)
                    rel = delta / max(abs(n), abs(m)) if n or m else 0
                    max_abs = max(max_abs, delta)
                    max_rel = max(max_rel, rel)
                    if name.startswith("n") or name == "bpEnhancers" or n == 0 or m == 0:
                        ok = n == m
                    else:
                        ok = rel < 1e-8
                else:
                    ok = (math.isnan(n) and math.isnan(m)) or n == m
            if not ok:
                errors.append(f"{key} {name}: original={a} packaged={b}")
                mismatches[name] = mismatches.get(name, 0) + 1
    result.update(exact_key_set=len(x)==len(expected) and len(y)==len(rows) and set(x)==set(y),
                  numeric_values_compared=checked, max_absolute_difference=max_abs, max_relative_difference=max_rel,
                  mismatch_counts=mismatches, mismatch_examples=errors[:12], passed=not errors)
    result["source_Lym_examples"] = [r for r in expected if r.get("trait") == "Lym" and
                                     ("threshold" not in r or abs(float(r["threshold"])-0.177)<1e-13)]
    return result


def original_execution(run):
    import re
    log=run/"snakemake-1.log"
    lines=log.read_text(errors="replace")
    steps=re.findall(r"^([0-9]+) of ([0-9]+) steps \(100%\) done$",lines,re.MULTILINE)
    stored=run/"original-execution-1.json"
    if stored.is_file():
        record=json.loads(stored.read_bytes())
        rc=record["original_exit"]
        if record["log_sha256"]!=sha(log):
            raise ValueError("Original execution log changed: "+str(log))
    else:
        rc=int((run.parent/(run.name+".driver.exit")).read_text().strip())
    if rc!=0 or len(steps)!=1 or int(steps[0][0])!=int(steps[0][1]) or "Complete log:" not in lines:
        raise ValueError("Original source workflow lacks a complete zero-exit run: "+str(run))
    return {"original_exit":rc,"completed_steps":int(steps[0][0]),"total_steps":int(steps[0][1]),
            "log_sha256":sha(log)}


def compare(a):
    a.out.mkdir(parents=True, exist_ok=False)
    out = a.out
    base = ["java", "-jar", str(a.jar), "gwas-e2g-benchmark"]
    genes = a.upstream / "resources/UKBiobank.ABCGene.anyabc.tsv"
    tss = a.upstream / "resources/genome_annotation/CollapsedGeneBound.hg38.intGENCODEv43.TSS500bp.bed"
    cases = []
    def add(mode, label, opts, source, keys, scope=lambda r: True):
        dest = out / label
        with (out / (label+".log")).open("x") as log:
            rc = subprocess.run([*base, mode, *map(str, opts), "--out", str(dest)],
                                stdout=log, stderr=subprocess.STDOUT).returncode
        record = {"operation": mode, "case": label, "java_exit": rc}
        if rc == 0:
            original = [r for r in read(source) if scope(r)]
            record.update(comparison(original, read(dest/"results.tsv"), keys, source, dest/"results.tsv"))
            if mode in ("link", "baseline"):
                ranks = dest/"rankings.tsv"
                with ranks.open() as stream:
                    record["ranking_rows"] = sum(1 for _ in stream)-1
                record["ranking_table_sha256"] = sha(ranks)
        else:
            record.update(passed=False, warning=(out/(label+".log")).read_text(errors="replace")[-1200:])
        cases.append(record)
    g = a.runs / "genome-linking"
    c = a.runs / "chromosome22"
    tmp = Path("tmp/GWAS_E2G_benchmarking/results") / METHOD
    gene_result = g / "results" / METHOD / "gene_linking/precisionRecall.traitByBiosample.tsv.gz"
    add("baseline", "genome-baseline", ["--genes",genes,"--tss",tss],
        g/"results/baseline/gene_linking/precisionRecall.byTrait.tsv.gz", ["trait","method"])
    for name, group, dirname, filename in [(SAMPLE,False, "biosamples", "enhancerPredictions.variantIntersection.tsv.gz"),
                                            ("ALL",True,"biosampleGroups","enhancerPredictions.variantIntersection.withGene.tsv.gz")]:
        opts=["--genes",genes,"--intersections",g/tmp/dirname/name/filename,"--biosample",name,
              "--method",METHOD,"--group",str(group).lower()]
        add("link","genome-link-"+name.lower(),opts,gene_result,["trait","biosample","group","intersectPoPS"],
            lambda r: r["biosample"]==name)
    res = c / "results" / METHOD
    ovl = res/"variant_overlap"
    stats = read(ovl/"bgOverlap.enhancerSetSize.thresholdedPredictions.tsv")
    fixed = [["biosample","overlaps","bpEnhancers","nCommonVariantsOverlappingEnhancers","biosampleGroup"]]
    for r in stats:
        n = r["biosample"]
        path = c/tmp/("biosamples" if n==SAMPLE else "biosampleGroups")/n/"enhancerPredictions.thresholded.variantIntersection.tsv.gz"
        fixed.append([n, str(path), r["bp_enhancers"], r["bg_variant_count"], str(n!=SAMPLE).lower()])
    write(out/"fixed.tsv", fixed)
    common = ["--variants",c/"results/variants/filteredGWASVariants.merged.sorted.tsv.gz",
              "--background-count",(c/"results/variants/bgVariants.distalNoncoding.count.txt").read_text().strip(),
              "--method",METHOD,"--trait-groups","ALL"]
    add("overlap","chr22-fixed",[*common,"--samples",out/"fixed.tsv"],
        ovl/"enrichmentRecall.thresholded.traitByBiosample.tsv.gz",["trait","biosample"])
    p=c/tmp/"biosamples"/SAMPLE
    write(out/"curve.tsv",[["biosample","overlaps","backgroundOverlaps"],[SAMPLE,
          p/"enhancerPredictions.variantIntersection.tsv.gz",p/"enhancerPredictions.bgVariantIntersection.tsv.gz"]])
    add("curve","chr22-curve",[*common,"--samples",out/"curve.tsv","--thresholds",res/"thresholdSpan.tsv","--biosample",SAMPLE],
        ovl/("enrichmentRecallAcrossThresholds.forBiosample"+SAMPLE+".tsv.gz"), ["trait","biosample","threshold"])
    engine={name:original_execution(a.runs/name) for name in ["genome-linking","chromosome22"]}
    status=all(r["passed"] for r in cases)
    receipt={"status":"PASS" if status else "FAIL","workflow_release":"1.0",
             "workflow_commit":"c43bee694c6abfa1cf54477fc433ba8e370ded18","jar_sha256":sha(a.jar),
             "original_Snakemake_completed_steps":{k.replace("-","_"):v["completed_steps"] for k,v in engine.items()},
             "original_runs":engine,
             "cases":cases,"scope":"Whole-map PBMC B linking across the supplied 94 GWAS traits and the complete paper-released silver standard. Overlap and curve use a matched independent chromosome-22 variant site background. The historical full-genome Synapse background remained inaccessible."}
    with (out/"ORIGINAL-COMPARISON.json").open("x") as w:json.dump(receipt,w,indent=2);w.write("\n")
    return 0 if status else 2


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","upstream","runs","out"):
        p.add_argument("--"+n,type=lambda s:Path(s).absolute(),required=True)
    sys.exit(compare(p.parse_args()))
