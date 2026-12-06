"""Replay the P153 archived stratified curve inputs through the packaged Java CLI."""
from collections import defaultdict
import argparse
import csv
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess
import urllib.request

STUDY = "8096f6548b112f97f0f2eb739f25c6c9dbdba8b4"
BASE = f"https://raw.githubusercontent.com/anderssonlab/scE2G_analysis/{STUDY}/3.Benchmarking/GWAS"
FILES = {
    "Blood_matched": ("fine", "a00e92d05d1b075f85d79205a67ec27e4d705dd02a3a3db628ab3a2fbb2e651f"),
    "Blood_all": ("coarse", "bc2dbc3d31629c5a47176e8830ad7386865255f09ecacc6e313e9afea2351901"),
    "K562_GM12878_ovl": ("coarse", "0dd3ec32cb26e5e3c846803e3610dc2735ddb4104b70fcd002d86c94d5764046"),
    "K562_GM12878_linking": ("coarse", "6931c75bd3b40051dc8891c03bc404bcbd760a0298dde011e48e7189e2f70fb2"),
}
COUNTS = ["nVariantsTotal", "nVariantsOverlappingEnhancers",
          "nCommonVariantsTotal", "nCommonVariantsOverlappingEnhancers"]
MEASURES = ["recall", "enrichment", "SE_log_enr", "CI_enr_low", "CI_enr_high",
            "p_enr", "p_adjust_enr", "recall_adjust", "SE_recall", "CI_recall_low", "CI_recall_high"]


def key(row):
    return row["method"], float(row["threshold"])


def table(text):
    return list(csv.DictReader(io.StringIO(text), delimiter="\t"))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def run_java(work, name, inputs, args):
    path = work / f"{name}.tsv"
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=["method", "threshold", *COUNTS],
                                extrasaction="ignore", delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(inputs)
    dest = work / name
    run = subprocess.run([args.java, "-jar", str(args.jar), "gwas-e2g-benchmark", "pool",
                          "--type", "curve", "--input", str(path), "--out", str(dest)],
                         capture_output=True, text=True)
    if run.returncode:
        raise RuntimeError(f"{name} failed ({run.returncode}): {run.stderr}\n{run.stdout}")
    rows = table((dest / "results.tsv").read_text(encoding="utf-8"))
    result = {key(r): r for r in rows}
    if len(result) != len(rows):
        raise ValueError(f"{name} produced duplicate pooling keys")
    return result


def counts(r):
    return tuple(int(r[c]) for c in COUNTS)


def numeric(value):
    return math.nan if value in ("", "NA", "NaN") else float(value)


def matches(col, a, b):
    if a == b or (math.isnan(a) and math.isnan(b)):
        return True
    if col in ("p_enr", "p_adjust_enr"):
        return math.isclose(a, b, rel_tol=1e-8, abs_tol=1e-305)
    return math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-12)


def check(label, args, differences):
    granularity, sha = FILES[label]
    name = f"{label}.values.tsv.gz"
    url = f"{BASE}/{granularity}_grained_analysis/enrichmentRecallCurves/{name}"
    if args.reference_dir:
        data = (args.reference_dir / name).read_bytes()
    else:
        with urllib.request.urlopen(url, timeout=120) as source:
            data = source.read()
    if digest(data) != sha:
        raise ValueError(f"Checksum mismatch for {name}")
    rows = table(gzip.decompress(data).decode("utf-8"))
    if any((r["biosample"] == "all_matched") != (r["trait"] == "all_matched") for r in rows):
        raise ValueError(f"Ambiguous study grouping in {name}")
    components = [r for r in rows if r["trait"] != "all_matched"]
    pooled = [r for r in rows if r["trait"] == "all_matched"]
    expected = {key(r): r for r in pooled}
    if len(expected) != len(pooled):
        raise ValueError(f"{name} has duplicate released aggregate keys")
    work = args.work / label
    work.mkdir()
    from_visible = run_java(work, "visible-strata", components, args)
    from_published = run_java(work, "published-counts", pooled, args)
    independent = defaultdict(lambda: [0] * len(COUNTS))
    for r in components:
        sums = independent[key(r)]
        for i, value in enumerate(counts(r)):
            sums[i] += value
    if set(independent) != set(from_visible) or any(
            tuple(v) != counts(from_visible[k]) for k, v in independent.items()):
        raise ValueError(f"{label}: Java differs from the independent sum of visible count rows")
    if expected.keys() != from_published.keys():
        raise ValueError(f"{label}: Java lost published pooled keys")
    visible_only = sorted(from_visible.keys() - expected.keys())
    for method, th in visible_only:
        differences.append([label,method,th,"component-only key",";".join(map(str,counts(from_visible[method,th]))),"unavailable"])
    missing = []
    omitted = []
    matched_counts = 0
    matched_all = 0
    stats_matches = 0
    adjustment_families = {}
    finite_error = dict.fromkeys(MEASURES, 0.)
    max_logp_error = 0.
    issues = []
    for k, ref in expected.items():
        v = from_visible.get(k)
        if v is None:
            missing.append(k)
            differences.append([label,*k,"pooled-only key","unavailable",";".join(map(str,counts(ref)))])
        elif counts(ref) != counts(v):
            omitted.append(k)
            if any(x > y for x, y in zip(counts(v), counts(ref))):
                issues.append([*k, "visible component exceeds reported pooled count", counts(ref), counts(v)])
            differences.append([label,*k,"published versus visible counts",";".join(map(str,counts(v))),";".join(map(str,counts(ref)))])
        else:
            matched_counts += 1
            if all(matches(c, numeric(ref[c]), numeric(v[c])) for c in MEASURES):
                matched_all += 1

        r = from_published[k]
        if counts(ref) != counts(r):
            raise ValueError(f"{label}: reported frozen counts changed for {k}")
        mismatch = []
        for c in MEASURES:
            a, b = numeric(ref[c]), numeric(r[c])
            if math.isfinite(a) and math.isfinite(b):
                finite_error[c] = max(finite_error[c], abs(a-b))
                if c == "p_enr" and min(a,b) > 1e-300:
                    max_logp_error = max(max_logp_error, abs(math.log(a)-math.log(b)))
            if not matches(c, a, b):
                mismatch.append(c)
        if not mismatch:
            stats_matches += 1
        elif mismatch == ["p_adjust_enr"] and numeric(ref["p_adjust_enr"]) > numeric(r["p_adjust_enr"]):
            # Other methods at this threshold can be omitted by the plotting filters.
            raw = numeric(ref["p_enr"])
            full_family = round(numeric(ref["p_adjust_enr"]) / raw)
            seen_family = round(numeric(r["p_adjust_enr"]) / numeric(r["p_enr"]))
            if full_family <= seen_family or not matches("p_adjust_enr", numeric(ref["p_adjust_enr"]), min(1., raw * full_family)):
                issues.append([*k, "invalid inferred Bonferroni family", raw, ref["p_adjust_enr"]])
            adjustment_families[str(k[1])] = {"published_methods": seen_family, "inferred_total_tests": full_family}
            differences.append([label,*k,"Bonferroni family needs hidden methods",r["p_adjust_enr"],ref["p_adjust_enr"]])
        else:
            for col in mismatch:
                issues.append([*k, col, ref[col], r[col]])
                differences.append([label,*k,col,r[col],ref[col]])
    return {"selection": label, "source_url": url, "source_bytes": len(data), "source_sha256": sha,
            "component_rows": len(components), "pooled_rows": len(pooled),
            "methods": sorted({k[0] for k in expected}), "checked_fields": COUNTS + MEASURES,
            "visible_pool_keys": len(from_visible), "all_visible_counts_match_independent_sums": True,
            "published_counts_recovered_from_visible_strata": matched_counts,
            "all_published_fields_recovered_from_visible_strata": matched_all,
            "pooled_keys_with_different_component_counts": len(omitted), "pooled_only_keys": len(missing),
            "component_only_keys": len(visible_only),
            "all_published_statistics_recovered_from_published_counts": stats_matches,
            "only_adjusted_probability_needs_larger_family": sum(1 for d in differences if d[0] == label and d[3] == "Bonferroni family needs hidden methods"),
            "adjustment_families_at_affected_thresholds": adjustment_families,
            "max_abs_error_from_published_counts": finite_error, "max_abs_log_p_error_above_1e-300": max_logp_error,
            "unexplained_differences": issues}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar", type=Path, required=True)
    p.add_argument("--java", default="java")
    p.add_argument("--work", type=Path, required=True, help="new, disposable output directory")
    p.add_argument("--reference-dir", type=Path, help="optional local copies of the four original curve archives")
    args = p.parse_args()
    args.jar = args.jar.resolve(strict=True)
    args.work = args.work.resolve()
    args.work.mkdir(parents=True, exist_ok=False)
    with args.jar.open("rb") as package:
        jar_sha = hashlib.file_digest(package, "sha256").hexdigest()
    differences = []
    selections = [check(label, args, differences) for label in FILES]
    diff = args.work / "P153-POOL-DIFFERENCES.tsv"
    with diff.open("w", newline="", encoding="utf-8") as out:
        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        writer.writerow(["comparison","method","threshold","difference","recalculated","released"])
        writer.writerows(differences)
    report = {"paper": "P153", "doi": "10.1038/s41588-026-02695-8", "study_source_commit": STUDY,
              "workflow_source_commit": "c43bee694c6abfa1cf54477fc433ba8e370ded18",
              "jar": {"sha256": jar_sha, "bytes": args.jar.stat().st_size},
              "command": "gwas-e2g-benchmark pool --type curve",
              "comparison": "Panel-level plotting filters are applied independently after pooling to the component rows and pooled rows. First pass sums the visible components with original multiplicity. Second pass evaluates the reported pooled counts. Unavailable observations are never imputed.",
              "count_vector_order": COUNTS, "counts_tolerance": "exact",
              "other_fields_tolerance": "rtol=1e-10, atol=1e-12", "probability_tolerance": "rtol=1e-8, atol=1e-305",
              "difference_table": {"file":diff.name, "rows":len(differences), "sha256":digest(diff.read_bytes())},
              "selections": selections}
    (args.work / "P153-POOLED.json").write_bytes((json.dumps(report, indent=2) + "\n").encode("utf-8"))
    for s in selections:
        print(s["selection"], s["published_counts_recovered_from_visible_strata"], s["pooled_rows"],
              s["all_published_statistics_recovered_from_published_counts"], len(s["unexplained_differences"]))
    if any(s["unexplained_differences"] for s in selections):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
