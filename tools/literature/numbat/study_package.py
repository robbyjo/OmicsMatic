"""Compare the packaged P117 clone calculation against the literal study R notebook."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess


def load(path):
    with path.open() as f:
        return {(r["embedding"], r["cluster"]): r for r in csv.DictReader(f, delimiter="\t")}


def run(stage, jar, sha):
    assert len(sha) == 64 and hashlib.sha256(jar.read_bytes()).hexdigest() == sha
    oracle = load(stage / "private/original-rmd.tsv")
    assert len(oracle) == 24
    merges = {}
    for profile in ["certified", "as-printed", "frequency-expanded"]:
        out = stage / "package" / profile
        subprocess.run(["java", "-jar", str(jar), "numbat", "clone-composition",
                        "--input", str(stage / "private" / (profile+".tsv")), "--out", str(out)], check=True)
        rows = load(out/"composition.tsv")
        expected = [k for k,r in oracle.items() if profile != "frequency-expanded" or int(r["normal"])+int(r["aberrant"])]
        assert set(rows) == set(expected)
        max_delta, finite_fractions, missing, empty = 0.0, 0, 0, 0
        for k in expected:
            v = rows[k]
            r = oracle[k]
            assert all(int(v[x]) == int(r[x]) for x in ("normal","aberrant"))
            if profile == "as-printed":
                assert v["status"] == "incomplete" and all(v[x] == "NA" for x in ("other","total","normal_fraction","aberrant_fraction","other_fraction"))
                missing += 1
            elif int(r["normal"])+int(r["aberrant"]):
                assert v["status"] == "complete" and int(v["other"]) == 0 and float(v["other_fraction"]) == 0
                assert int(v["total"]) == int(r["normal"]) + int(r["aberrant"])
                for x in ["normal_fraction","aberrant_fraction"]:
                    max_delta = max(max_delta, abs(float(v[x])-float(r[x])))
                    finite_fractions += 1
            else:
                assert v["status"] == "empty" and int(v["total"]) == 0
                for x in ["normal_fraction","aberrant_fraction"]:
                    assert v[x] == "NA" and float(r[x]) == 0
                empty += 1
        assert max_delta < 1e-14
        merges[profile] = dict(cluster_rows=len(rows), original_class_counts_matched=2*len(rows),
                               finite_original_r_fraction_comparisons=finite_fractions,
                               max_abs_error_versus_R_export=max_delta if finite_fractions else None,
                               missing_other_denominators=missing, undefined_empty_rows=empty,
                               result_sha256=hashlib.sha256((out/"composition.tsv").read_bytes()).hexdigest())
    result = dict(status="PASS", jar_sha256=sha, comparisons=merges,
        original="Four literal P117 ClonalAnalysis.Rmd R expressions for the two embeddings, applied to a transparent frequency expansion of printed aggregates.",
        note="The R plotting routine maps an empty cluster's undefined fractions to zero for display. Java reports NA with status empty. Raw mode emits groups represented by at least one row. An uncertified Other count remains missing even when both published clone counts are present.",
        source_inference="No original donor fit, allelic observations, or cell-specific clones were released in the examined sources. The frequency expansion checks published tables and proportions; its row counters are anonymous artificial multiplicities.")
    (stage/"STUDY-PACKAGE.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("stage", type=Path)
    p.add_argument("jar",type=Path)
    p.add_argument("--sha256",required=True)
    a=p.parse_args()
    run(a.stage.resolve(),a.jar.resolve(),a.sha256)
