"""Compare the packaged ordinary SAINTexpress scorer to release 3.6.1 and a scalar oracle."""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
from native_oracle import fit

METRICS = ("AvgP", "MaxP", "TopoAvgP", "TopoMaxP", "SaintScore", "logOddsScore", "FoldChange", "BFDR")


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def table(path):
    with path.open() as inp:
        return list(csv.DictReader(inp, delimiter="\t"))


def absdiff(x, y):
    if x == y:
        return 0.
    if math.isfinite(x) and math.isfinite(y):
        return abs(x - y)
    raise ValueError(f"Different nonfinite values {x!r} and {y!r}")


def run(command, work):
    with (work/"run.log").open("w") as log:
        subprocess.run([str(x) for x in command], cwd=work, stdout=log, stderr=subprocess.STDOUT, check=True)


def controlled(path):
    path.mkdir()
    (path/"prey.dat").write_text("A\t87\tA\nP1\t20\tP1\nP2\t20\tP2\nP3\t21\tP3\nP4\t55\tP4\nP5\t88\tP5\n")
    (path/"bait.dat").write_text("r1\tA\tT\nr2\tA\tT\nr3\tB\tT\nc1\tcontrol\tC\nc2\tcontrol\tC\nc3\tcontrol\tC\n")
    rows = []
    counts = {"A": [23,14,3,0,0,0], "P1": [16,9,11,1,1,1], "P2": [16,9,11,1,1,1],
              "P3": [1,0,1,0,0,0], "P4": [0,0,1,2,12,3], "P5": [4,10,1,3,4,3]}
    for protein, profile in counts.items():
        for i, count in enumerate(profile):
            if count or (protein == "P4" and i == 0):
                rows.append("\t".join((("r1","r2","r3","c1","c2","c3")[i],("A","A","B","control","control","control")[i],
                                       protein,str(count))))
    (path/"inter.dat").write_text("\n".join(rows)+"\n")


def compare(jar, binary, case, input_dir, label, ncounts, ncontrols, frequency):
    case.mkdir()
    original = case/"direct"
    original.mkdir()
    files = [input_dir/(name+".dat") for name in ("inter","prey","bait")]
    run([binary,"-R",ncounts,"-L",ncontrols,"-f",frequency,*files], original)
    packaged = case/"packaged"
    run(["java","-jar",jar,"saintexpress","score","--interactions",files[0],"--prey",files[1],
         "--bait",files[2],"--ncounts",ncounts,"--ncontrols",ncontrols,"--frequency",frequency,"--out",packaged], case)
    ref = table(original/"list.txt")
    display = table(packaged/"list.txt")
    scores = table(packaged/"scores.tsv")
    assert ref and len(ref) == len(display) == len(scores)
    assert list(ref[0]) == list(display[0]) and len(ref[0]) == 17
    manifest = (packaged/"manifest.yaml").read_text()
    prior = float(re.search(r"^log_prior_odds: (.+)$", manifest, re.M)[1])
    exact_prior, _ = fit(*files, ncounts, ncontrols)
    _, expected = fit(*files,ncounts,ncontrols,fixed_prior=prior)
    source_deltas = {k:0. for k in METRICS}
    numeric_deltas = {k:0. for k in ("AvgP","MaxP","logOddsScore","FoldChange","BFDR")}
    mismatch = collections.Counter()
    decisions = strict_decisions = accepted = identical = nonfinite = 0
    for r, d, s in zip(ref,display,scores):
        key = r["Bait"],r["Prey"]
        assert key==(d["Bait"],d["Prey"])==(s["Bait"],s["Prey"])
        for k in r.keys()-set(METRICS): assert r[k]==d[k], (label,k,key)
        for k in METRICS:
            delta = absdiff(float(d[k]),float(r[k]))
            source_deltas[k] = max(source_deltas[k],delta)
            mismatch[k] += int(delta>0)
        for k in numeric_deltas:
            x,y = float(s[k]),expected[key][k]
            delta = absdiff(x,y)
            numeric_deltas[k] = max(numeric_deltas[k],delta)
            nonfinite += not math.isfinite(x)
        identical += r==d
        rr,rd=float(r["BFDR"]),float(d["BFDR"])
        decisions += (rr<=.05)!=(rd<=.05)
        strict_decisions += (rr<.05)!=(rd<.05)
        accepted += rr<=.05

    # Check the strict tie convention separately from small inter-library differences in log-gamma.
    # For every distinct native unrounded average, enumerate all rows with a strictly higher average.
    avgs = [float(r["AvgP"]) for r in scores]
    lookup = {}
    for q in set(avgs):
        higher = [1-p for p in avgs if p>q]
        lookup[q] = sum(higher)/len(higher) if higher else 0.
    bfdr_formula_error = max(abs(float(r["BFDR"])-lookup[p]) for p,r in zip(avgs,scores))
    original_byte_identical = (original/"list.txt").read_bytes() == (packaged/"list.txt").read_bytes()
    checks = {
        "release_list_byte_identical": original_byte_identical,
        "independent_bfdr": numeric_deltas["BFDR"] < 1e-11,
        "counts_and_order": True, "source_display_within_last_digit": all(v<=.010000001 for v in source_deltas.values()),
        "direct_bfdr_decisions": decisions==0 and strict_decisions==0, "brute_force_native_bfdr": bfdr_formula_error<1e-11,
        "independent_likelihood": all(numeric_deltas[k]<1e-8 for k in ("AvgP","MaxP","FoldChange","logOddsScore")),
    }
    return dict(source_rows=len(ref), source_bfdr_at_most_0_05=accepted,
                source_bfdr_threshold_disagreements=decisions, source_bfdr_strict_disagreements=strict_decisions,
                printed_max_abs_difference=source_deltas, printed_different_cells=dict(mismatch), all_identical_rows=identical,
                original_byte_identical=original_byte_identical, exact_count_fields=True, nonfinite_fields_identical=nonfinite, log_prior_odds=prior,
                closed_form_reference_log_prior_odds=exact_prior, independent_max_abs_difference=numeric_deltas,
                brute_force_bfdr_error=bfdr_formula_error, original_sha256=sha(original/"list.txt"),
                native_sha256=sha(packaged/"list.txt"), input_sha256={p.name:sha(p) for p in files}, checks=checks)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("jar","binary","tip49","out"): parser.add_argument("--"+name,type=Path,required=True)
    args = parser.parse_args()
    jar, binary, tip49, root = (getattr(args,k).resolve() for k in ("jar","binary","tip49","out"))
    root.mkdir()
    controls = root/"controlled-input"
    controlled(controls)
    configs = (("tip49",tip49,100,100,.5),("tip49-top",tip49,1,3,.5),("controlled",controls,100,100,.5),
               ("controlled-frequency",controls,100,100,.15))
    cases = {name:compare(jar,binary,root/name,inputs,name,r,l,f) for name,inputs,r,l,f in configs}
    invariant = all(cases["controlled"][k]==cases["controlled-frequency"][k] for k in ("original_sha256","native_sha256"))
    passed = invariant and all(all(c["checks"].values()) for c in cases.values())
    receipt=dict(status="PASS" if passed else "FAIL", version="3.6.1", jar_sha256=sha(jar),
                 upstream_binary_sha256=sha(binary), cases=cases, frequency_invariant=invariant,
                 scope="Spectral counts, no prey-prey network; original list.txt threshold and unrounded native computations.")
    (root/"NATIVE-QUALIFICATION.json").write_text(json.dumps(receipt,indent=2,sort_keys=True,allow_nan=False)+"\n")
    if not passed: raise SystemExit("FAIL. See NATIVE-QUALIFICATION.json")
    print(sha(root/"NATIVE-QUALIFICATION.json"))


if __name__ == "__main__":
    main()
