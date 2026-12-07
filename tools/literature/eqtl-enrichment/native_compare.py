"""Run the packaged statistical benchmark and compare each tissue, biosample, score and distance with the original release."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess

ENR = ("nVariantsOverlappingEnhancers", "nVariantsGTExTissue", "nCommonVariantsOverlappingEnhancers",
       "nCommonVariants", "enrichment", "CI_enr_low", "CI_enr_high", "SE_log_enr", "p_adjust_enr")
RECALL = ("nVariantGenePairsOverlappingEnhancers", "nVariantsOverlappingEnhancersCorrectGene",
          "total.variants", "recall.total", "recall.linking", "correctGene.ifOverlap")
METHODS = {"scE2G_multiome": ("E2G.Score.qnorm", False, 0.177), "distance": ("distance", True, -54190)}
PAIRS = {"BMMC22_B1_B": ("B1_B", "B"), "BMMC22_NK": ("NK", "NK")}

def digest(path):
    with path.open("rb") as reader:
        return hashlib.file_digest(reader, "sha256").hexdigest()

def stream(path):
    return gzip.open(path, "rt", newline="") if path.suffix == ".gz" else path.open(newline="")

def number(s):
    return math.nan if s in ("", "NA", "NaN") else float(s)

def same(a, b):
    if math.isnan(a) or math.isnan(b):
        return math.isnan(a) and math.isnan(b)
    if a == b:
        return True
    return math.isclose(a, b, rel_tol=3e-10, abs_tol=1e-286)

def rows(paths, cols, distance):
    result = {}
    for path in paths:
        with stream(path) as f:
            for row in csv.DictReader(f, delimiter="\t"):
                axis = (int(row["distance_min"]), int(row["distance_max"])) if distance else (float(row["threshold"]),)
                key = (row["Biosample"], row["GTExTissue"], *axis)
                if key in result:
                    raise ValueError(f"Duplicate output key in {path}: {key}")
                result[key] = [number(row[k]) for k in cols]
    return result

def compare(original, native, fields, distance):
    exp = rows(original, fields, distance)
    obs = rows([native], fields, distance)
    missing, extra = exp.keys()-obs.keys(), obs.keys()-exp.keys()
    examples = []
    checks = errors = 0
    max_rel = {field: 0 for field in fields}
    for key in sorted(exp.keys() & obs.keys()):
        for label, a, b in zip(fields, exp[key], obs[key]):
            checks += 1
            if math.isfinite(a) and math.isfinite(b) and a != 0:
                max_rel[label] = max(max_rel[label], abs(b / a - 1))
            if not same(a, b):
                errors += 1
                if len(examples) < 10:
                    examples.append({"key": key, "field": label, "source": str(a), "native": str(b)})
    return {"passed": not (errors or missing or extra), "source_rows": len(exp), "native_rows": len(obs),
            "numeric_checks": checks, "differences": errors, "max_relative": max_rel,
            "missing_keys": sorted(missing)[:5], "extra_keys": sorted(extra)[:5], "examples": examples}

def command(jar, op, opts, dest):
    argv = ["java", "-XX:ActiveProcessorCount=3", "-Xmx12g", "-jar", str(jar), "eqtl-enrichment", op]
    for key, value in opts.items():
        argv.extend(["--"+key, str(value)])
    subprocess.run([*argv, "--out", str(dest)], check=True)

def run(jar, root, runtime, work):
    work.mkdir(parents=True, exist_ok=True)
    genome = runtime/"source/resources/genome_annotation"
    for method, (score, invert, cutoff) in METHODS.items():
        folder = work/method
        folder.mkdir(exist_ok=True)
        manifest, mapping = folder/"annotations.tsv", folder/"map.tsv"
        manifest.write_text("biosample\tpath\tscore_column\tinvert\n" + "".join(
            f"{name}\t{root}/inputs/{source}.tsv.gz\t{score}\t{str(invert).lower()}\n"
            for name, (source, _) in PAIRS.items()))
        mapping.write_text("tissue\tbiosample\n" + "".join(f"{tissue}\t{name}\n" for name, (_, tissue) in PAIRS.items()))
        prep = folder/"prepare"
        command(jar, "prepare", {"eqtls": root/"inputs/eqtl.tsv.gz", "background": root/"inputs/background.regional.bed",
            "partition": genome/"PartitionCombined.bed", "tss": genome/"CollapsedGeneBounds.hg38.intGENCODEv43.TSS500bp.bed6",
            "chrom-sizes": genome/"GRCh38_EBV.chrom.sizes.tsv", "predictions-manifest": manifest, "pip": 0.5}, prep)
        command(jar, "benchmark", {"variants": prep/"variants.bed", "background": prep/"background.bed",
            "predictions": prep/"predictions.bed", "map": mapping, "method": method, "threshold": cutoff,
            "steps": 10, "alpha": 0.05}, folder/"benchmark")

def verify(jar, root, work, receipt):
    record = {"jar_sha256": digest(jar), "source_commit": "b04a2a1aaf4c5a2a811347289981e217579d239b",
              "population": "Public chromosome 19, 21 and 22 benchmark with B and NK eQTLs, B1_B and NK annotations, and the documented public regional common-variant panel.",
              "methods": {}}
    passed = True
    for name in METHODS:
        src = root/"direct/results"/name
        obs = work/name/"benchmark"
        checks = {}
        for out, originals, cols, distance in [
            ("enrichment.tsv", [src/"enrichmentTables/enrichmentTable.acrossThresholds.tsv.gz"], ENR, False),
            ("recall.tsv", [src/"recallTables/recallTable.acrossThresholds.tsv.gz"], RECALL, False),
            ("distance-enrichment.tsv", list((src/"enrichmentTables").glob("*Kb.tsv")), ENR, True),
            ("distance-recall.tsv", [src/"recallTables/recallTable.byDistance.tsv"], RECALL, True)]:
            checks[out] = compare(originals, obs/out, cols, distance)
        original_span = [float(s) for s in (src/"intermediate/thresholdSpan.tsv").read_text().splitlines()]
        native_span = [float(s) for s in (obs/"thresholds.tsv").read_text().splitlines()]
        checks["thresholds.tsv"] = {"source": original_span, "native": native_span, "passed": original_span == native_span}
        passed &= all(c["passed"] for c in checks.values())
        record["methods"][name] = checks
    record["passed"] = passed
    receipt.write_text(json.dumps(record, indent=2, allow_nan=False)+"\n")
    if not passed:
        raise ValueError(f"Native/source mismatch; see {receipt}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("action", choices=["run", "compare"])
    for arg in ("jar", "original-run", "runtime", "work", "receipt"):
        ap.add_argument("--"+arg, type=Path, required=arg != "receipt")
    args = ap.parse_args()
    if args.action == "run":
        run(args.jar.resolve(), args.original_run.resolve(), args.runtime.resolve(), args.work.resolve())
    else:
        if not args.receipt:
            ap.error("comparison requires --receipt")
        verify(args.jar, args.original_run, args.work, args.receipt)
