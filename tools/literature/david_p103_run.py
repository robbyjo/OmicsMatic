"""Compare the packaged DAVID routes with genuine paper rows and independent R probabilities."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

from david_p103_prepare import CATEGORIES, GROUPS, HEADER


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def near(x, y, rel=1e-8, abs_tol=0):
    return math.isclose(float(x), float(y), rel_tol=rel, abs_tol=abs_tol)


def by_term(rows, col, term):
    lookup = {(r[col], r[term]): r for r in rows}
    if len(lookup) != len(rows):
        raise ValueError("Duplicate category and term")
    return lookup


def execute(command, destination):
    result = subprocess.run(command, capture_output=True, text=True, encoding="utf8", errors="replace")
    destination.with_suffix(".log").write_text(result.stdout + result.stderr, encoding="utf8")
    if result.returncode:
        raise RuntimeError(f"Tool returned {result.returncode} for {destination.name}. See the adjacent log.")


def verify(stage, group, mapped, mode):
    prepared = stage / "prepared"
    rows = read(prepared / f"{group}-chart.txt")
    reference = by_term(read(stage / "reference" / f"{group}-statistics.tsv"), "Category", "Term")
    product = stage / mode / group / "chart.tsv"
    native = mode == "native"
    observed = by_term(read(product), "category" if native else "Category", "term" if native else "Term")
    if set(observed) != set(reference):
        raise ValueError("Term identities changed")
    measures = Counter()
    families = {}
    selected = {cat: [] for cat in CATEGORIES}
    for r in rows:
        key = r["Category"], r["Term"]
        got, ref = observed[key], reference[key]
        if native:
            for output, column in (("count","Count"), ("list_total","List Total"), ("pop_hits","Pop Hits"), ("pop_total","Pop Total")):
                if int(got[output]) != int(r[column]):
                    raise ValueError(f"Count differs at {key}")
            for output, column in (("fisher_p","reference_fisher"), ("ease_p","reference_ease"), ("jackknife_mass_p","reference_mass"),
                                   ("fold_enrichment","reference_fold")):
                if not near(got[output], ref[column]):
                    raise ValueError(f"Independent R and Java differ for {key} {column}: {got[output]} / {ref[column]}")
                measures[column] += 1
            if not near(got["percent"], 100*int(r["Count"])/mapped) or not near(got["percent"],r["%"]):
                raise ValueError("Percent of mapped genes changed")
            if got["benjamini"] != "NA" or got["bonferroni_sidak"] != "NA":
                raise ValueError("Adjusted probabilities were computed from a partial chart")
            measures["deposited_fold_matches"] += near(got["fold_enrichment"],r["Fold Enrichment"])
            measures["deposited_raw_matches_upper_tail"] += near(got["ease_p"],r["PValue"])
            measures["deposited_raw_matches_mass"] += near(got["jackknife_mass_p"],r["PValue"])
            measures["deposited_raw_matches_neither"] += not any(near(got[k],r["PValue"]) for k in ("ease_p","jackknife_mass_p"))
            measures["deposited_bh_matches_reconstruction_abs1e-9"] += near(ref["bh_from_reported_p_with_inferred_tests"],r["Benjamini"],0,1e-9)
            value = float(r["Benjamini"])
        else:
            for column in HEADER:
                if column in ("Category","Term","Genes"):
                    if got[column] != r[column]:
                        raise ValueError(f"Original reader changed {key} {column}")
                elif not near(got[column],r[column],rel=1e-12):
                    raise ValueError(f"Original reader changed {key} {column}: {got[column]} != {r[column]}")
                measures["original_fields"] += 1
            value = float(got["Benjamini"])
        if value < .05 and int(r["Count"]) > 223:
            selected[key[0]].append(key[1])
    for cat in CATEGORIES:
        rr = [r for r in reference.values() if r["Category"] == cat]
        sizes = {int(r["inferred_tests"]) for r in rr}
        if len(sizes) != 1:
            raise ValueError("Inconsistent multiple-testing family estimate")
        families[cat] = dict(reported_rows=len(rr), inferred_tests=sizes.pop(),
            max_abs_sidak_vs_original=max(abs(float(r["reconstructed_sidak"])-float(r["Bonferroni"])) for r in rr),
            max_abs_reconstructed_bh_vs_original=max(abs(float(r["bh_from_reported_p_with_inferred_tests"])-float(r["Benjamini"])) for r in rr))
    if group == "ddg2p":
        expected = read(prepared / "known-enriched.tsv")
        if {(r["category"], r["term"]) for r in expected} != {(cat,t) for cat,terms in selected.items() for t in terms}:
            raise ValueError("Known DD term selection differs from source cells")
    return dict(rows=len(rows), counters=dict(measures), families=families,
                group_threshold_counts={k:len(v) for k,v in selected.items()}, output_sha256=sha(product))


def run(stage, jar, java, mode, rscript, library):
    out = stage / mode
    out.mkdir()
    prep = json.loads((stage / "prepared/preparation.json").read_bytes())
    runs = {}
    for group in GROUPS:
        dst = out / group
        mapped = prep["groups"][group]["mapped_total"]
        prefix = [str(java), "-jar", str(jar), "david"]
        if mode == "native":
            call = ["rescore", "--input", str(stage/"prepared"/f"{group}-margins.tsv"), "--mapped-total", str(mapped)]
        else:
            call = ["read-chart-original", "--input", str(stage/"prepared"/f"{group}-chart.txt"),
                    "--rscript", str(rscript)]
            if library:
                call.extend(["--r-library", str(library)])
        execute(prefix+call+["--out",str(dst),"--no-config","--no-log"], dst)
        runs[group] = verify(stage, group, mapped, mode)
    rec = dict(mode=mode, jar_sha256=sha(jar), inputs_sha256=sha(stage/"prepared/preparation.json"), groups=runs)
    (out / "RUN.json").write_text(json.dumps(rec, indent=2)+"\n", encoding="utf8")
    return rec


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--stage", required=True, type=Path)
    p.add_argument("--jar", required=True, type=Path)
    p.add_argument("--java", default="java")
    p.add_argument("--mode", choices=("native","original"), required=True)
    p.add_argument("--rscript")
    p.add_argument("--r-library")
    args = p.parse_args()
    if args.mode == "original" and not args.rscript:
        p.error("The original comparison requires --rscript")
    run(args.stage, args.jar, args.java, args.mode, args.rscript, args.r_library)
