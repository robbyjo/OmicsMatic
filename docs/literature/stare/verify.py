# SPDX-License-Identifier: GPL-3.0-or-later
"""P153. Compare gABC with exact rational controls and audit the released blood summary tables."""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import gzip
from hashlib import sha256
from io import StringIO
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from urllib.request import urlopen

PMC = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13447104.1/"
RAW = "https://raw.githubusercontent.com/"
STARE = RAW+"SchulzLab/STARE/ad36c5e82b70f587eefc8a852c09d3956621ec7b/Code/"
SCE2G = RAW+"EngreitzLab/scE2G/754ce2af985d201cf1a2e3e692aed09d233a16f1/"
ABC = RAW+"broadinstitute/ABC-Enhancer-Gene-Prediction/4d57d25b324e5f075d7cb842750b78827f4502dc/"
GWAS = (RAW+"anderssonlab/scE2G_analysis/8096f6548b112f97f0f2eb739f25c6c9dbdba8b4/"
        "3.Benchmarking/GWAS/coarse_grained_analysis/")
FILES = {
    "article": (PMC+"PMC13447104.1.xml",
                "0a31c7538c9f597b5d197d9e5c9af0c2d95e08c8679968460fb4138405dfd07a"),
    "supplement": (PMC+"41588_2026_2695_MOESM1_ESM.pdf",
                   "61fe13854deea0026daa6641d49b140a3c5680c8c63e6ddc06a832282498ca84"),
    "stare": (STARE+"STARE_ABCpp.cpp",
              "cf7836619b5372ba53bc74bafa3bda0ff2cfb2c76cdf06ad1af6f573bd989833"),
    "sce2g": (SCE2G+"workflow/rules/sc_predictions.smk",
              "2e8ac07696cec28146389922b7ad38b7b7760847a3a1ea891b073e7bbe612087"),
    "counts": (ABC+"workflow/scripts/neighborhoods.py",
               "fe5ce5281aae26a2cfeba5a835ebae5031d9085fbc6c10d59719c801385809bd"),
    "curves": (GWAS+"enrichmentRecallCurves/Blood_all.values.tsv.gz",
               "bc2dbc3d31629c5a47176e8830ad7386865255f09ecacc6e313e9afea2351901"),
    "threshold": (GWAS+"thresholdedPerformanceComparison/Blood_all.variantOverlap.tsv",
                  "4d10954e5a685343c5167a2ad8d1cfb260aca84fcdedb83e7b139e18eac62523"),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fetch(key):
    url, digest = FILES[key]
    with urlopen(url, timeout=90) as f:
        data = f.read(6_000_000)
    require(sha256(data).hexdigest() == digest, f"Unexpected SHA-256 of {key}")
    return data


def source_rules():
    # Supplementary Note 11.10 on page 41 was inspected separately. Check the exact PDF here.
    require(fetch("supplement").startswith(b"%PDF"), "supplement format")
    for key, snippets in {
        "article": ["STARE (v1.0.4)", "STARE (gABC)", "power law"],
        "stare": ["pow(max(distance, 5000), -1)", "current_contact / matching_peak.contact_sum",
                  "current_activity * current_contact", "candidate_activities[r][a_col * 2 + 1] / this_sum",
                  "this_score >= abc_cutoff", 'SetOptionalInput(i_tss_type, "all_tss")'],
        "sce2g": ['"Neighborhoods", "EnhancerList.txt"'],
        "counts": ["CountReads.bedgraph"],
    }.items():
        text = fetch(key).decode("utf-8")
        for snippet in snippets:
            require(snippet in text, f"Missing source expression in {key}")


def write(path, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(rows)


def invoke(root, args, op, file, status=0):
    tag = op+str(status)
    cmd = [args.java.resolve(), "-Xmx192m", "-jar", args.jar.resolve(), "stare", op,
           "--input", file, "--out", tag, "--no-config", "--no-log"]
    p = subprocess.run(cmd, cwd=root, capture_output=True, text=True, errors="replace", timeout=120)
    dest = root/tag
    require(p.returncode == status, f"{tag} returned {p.returncode}\n{p.stdout}\n{p.stderr}")
    require(json.loads((dest/"analysis-status.json").read_bytes())["exit_code"] == status, "status mismatch")
    if status:
        marker = {2: "FAIL2", 3: "SKIP3"}[status]
        require(marker in p.stderr and marker in (dest/"WARNINGS.md").read_text(encoding="utf8"), "diagnostics")
        require(not list(dest.glob("*.tsv")), "partial result")
        return
    with (dest/(op+".tsv")).open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with (dest/"summary.tsv").open(encoding="utf8", newline="") as f:
        summary = {r["metric"]: int(r["count"]) for r in csv.DictReader(f, delimiter="\t")}
    return rows, summary


def check_pairs(root, args, op):
    # Use exact rational sums of squared contacts, independently of Java's per-site accumulation.
    data = [["stratum_id", "left_id", "right_id", "site_id", "count", op]]
    inputs = defaultdict(list)
    totals = Counter()
    activity = {}
    for s in range(3):
        for a in range(10):
            for b in range(6):
                n = 1 + ((s+b) % 4)
                x = (a*(s+1)*193) % 167
                activity[s, a] = x
                for k in range(n):
                    d = (s*19001 + a*3001 + b*1123 + k*991)**2 % 5_000_001
                    q = (s*7+a*5+b*3+k) % 13
                    c = Fraction(1, max(d, 5000)) if op == "distance" else Fraction(q)
                    data.append([s, a, b, k, x, d if op == "distance" else q])
                    inputs[s, a, b].append(c)
                    totals[s, a] += c
    write(root/(op+".tsv"), data)
    rows, summary = invoke(root, args, op, op+".tsv")
    prod = {key: activity[key[:2]]*sum(c*c for c in v)/totals[key[:2]] for key, v in inputs.items()}
    sums = Counter()
    for (s, a, b), val in prod.items():
        sums[s, b] += val
    require(len(rows) == len(inputs), "pair coverage")
    err = 0.0
    for key, row in zip(inputs, rows):
        s, a, b = key
        require(tuple(int(row[f+"_id"]) for f in ("stratum", "left", "right")) == key, "order")
        values = inputs[key]
        mean = sum(values)/len(values)
        score = prod[key]/sums[s, b]
        require(row["status"] == ("included" if score else "zero_activity"), "zero cutoff")
        for col, expected in {"left_total_contact": totals[s, a], "mean_contact": mean,
                              "adapted_activity": mean*activity[s, a]/totals[s, a],
                              "product": prod[key], "right_total_product": sums[s, b], "gABC": score}.items():
            require(math.isclose(float(row[col]), float(expected), rel_tol=1e-13), col)
        err = max(err, abs(float(row["gABC"])-float(score)))
    return dict(summary=summary, exact_fraction_checks=6*len(rows), max_score_error=round(err, 18))


def study_rows(data):
    return [r for r in csv.DictReader(StringIO(data.decode()), delimiter="\t") if r["method"] == "STARE"]


def check_benchmark(root, args):
    curves = study_rows(gzip.decompress(fetch("curves")))
    threshold = study_rows(fetch("threshold"))
    counts = Counter(r["biosample"] for r in curves)
    require(counts == {"PBMC5": 43, "BMMC5": 44, "all_matched": 44} and len(threshold) == 1, "public rows")
    selected = [r for r in curves if float(r["threshold"]) == 0.004]
    require(len(selected) == 3, "curve selection")
    pooled = next(r for r in selected if r["biosample"] == "all_matched")
    fixed = threshold[0]
    fields = ["nVariantsOverlappingEnhancers", "nVariantsTotal", "nCommonVariantsOverlappingEnhancers",
              "nCommonVariantsTotal", "recall", "enrichment"]
    for col in fields[:4]:
        require(sum(int(r[col]) for r in selected if r is not pooled) == int(pooled[col]), col)
    require([int(pooled[k]) for k in fields[:4]] == [3675, 17282, 1078561, 19493220], "pooled curve")
    require([int(fixed[k]) for k in fields[:4]] == [3675, 17282, 1078565, 19493220], "fixed threshold")
    source = curves+threshold
    write(root/"aggregates.tsv", [["id", *fields]]+[[i, *(r[k] for k in fields)] for i, r in enumerate(source)])
    rows, summary = invoke(root, args, "benchmark", "aggregates.tsv")
    require(len(rows) == summary["matched"] == len(source), "benchmark coverage")
    output = ["recall", "enrichment", "SE_log_enr", "CI_enr_low", "CI_enr_high",
              "recall_adjust", "SE_recall", "CI_recall_low", "CI_recall_high"]
    err = 0.0
    for i, (r, ref) in enumerate(zip(rows, source)):
        require(int(r["id"]) == i and r["status"] == "matched", "reconstruction")
        for col in output:
            error = abs(float(r[col])-float(ref[col]))
            require(error <= 1e-10, f"{col} difference at row {i}")
            err = max(err, error)
    return dict(summary=summary, curve_rows=counts, statistics_checked=len(source)*len(output),
                max_abs_difference=round(err, 16), curve_at_0_004={k: pooled[k] for k in fields},
                threshold_table={k: fixed[k] for k in fields})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "java", "jar", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    args = parser.parse_args()
    if args.out.exists():
        parser.error("--out requires a new file")
    source_rules()
    with TemporaryDirectory(dir=args.source) as folder:
        root = Path(folder)
        report = dict(distance=check_pairs(root, args, "distance"), contact=check_pairs(root, args, "contact"),
                      blood=check_benchmark(root, args))
        invoke(root, args, "distance", "missing.tsv", 3)
        invoke(root, args, "distance", "aggregates.tsv", 2)
    report.update(jar_sha256=sha256(args.jar.read_bytes()).hexdigest(), missing=3, invalid=2,
                  upstream_sha256={key: value[1] for key, value in FILES.items()})
    with args.out.open("x", encoding="utf8") as f:
        json.dump(report, f, sort_keys=True, indent=2, allow_nan=False)
        f.write("\n")


if __name__ == "__main__":
    main()
