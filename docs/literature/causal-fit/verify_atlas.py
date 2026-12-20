# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare R046 Java preparation to public observations and the pinned LIANA+ runtime."""
import argparse
import csv
import hashlib
from importlib.metadata import version, PackageNotFoundError
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
from tempfile import TemporaryDirectory
from urllib.error import URLError

HERE = Path(__file__).resolve().parent
PINS = {"liana": "1.0.4", "corneto": "0.9.1a5", "cvxpy": "1.3.1", "pandas": "2.0.3",
        "numpy": "1.24.4", "scipy": "1.10.1"}


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(file):
    with file.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def triples(path):
    return [(r["source"], int(r["mor"]), r["target"]) for r in read(path)]


def scores(path):
    rows = read(path)
    result = {r["node"]: float(r["score"]) for r in rows}
    check(len(result) == len(rows), "Duplicate score")
    return result


def signed(graph):
    return [(next(iter(s)), int(attr["interaction"]), next(iter(t)))
            for (s, t), attr in zip(graph.edges, graph.edge_properties, strict=True)]


def run(args, tmp):
    # Use only the graph code. No proprietary solver import or optimization.
    sys.modules["gurobipy"] = None
    import liana as li
    import pandas as pd
    from liana.method.fun._causalnet import _weights_to_penalties

    ref = runpy.run_path(str(HERE / "atlas_reference.py"))["reference"]()
    ppi = tmp / "ppis.csv"
    ppi.write_bytes(ref["ppi"])
    prior = tmp / "prior"

    def jar(options, target, code=0):
        proc = subprocess.run([args.java, "-XX:ActiveProcessorCount=2", "-jar", args.jar, *options,
                               "--out", target, "--no-log", "--no-config"], env=os.environ, cwd=tmp,
                              timeout=240, capture_output=True)
        check(proc.returncode == code, f"{options[1]} exit {proc.returncode} {proc.stderr[-600:]!r}")
        status = json.loads((target / "analysis-status.json").read_text(encoding="utf8"))
        check(status["exit_code"] == code, "Inconsistent exit code")
        if options[0] == "causal-fit":
            check((target / "WARNINGS.md").is_file(), "Missing warnings")
        if code:
            check(not list(target.glob("*.tsv")), "Published partial tables")
        return status["status"]

    prepare = ["causal-fit", "prepare", "--profile", "r046", "--network", ppi]
    check(jar(prepare, prior) == "completed-with-warnings", "Missing preparation status")
    check(not (prior / "weights.tsv").exists() and "Fit skipped" in
          (prior / "WARNINGS.md").read_text(encoding="utf8"), "Fictitious weights")
    check(triples(prior / "network.tsv") == ref["network"], "Full ordered signed prior differs")
    check(triples(prior / "retained.tsv") == ref["retained"], "Retained signed prior differs")
    summary = {r["metric"]: int(r["value"]) for r in read(prior / "summary.tsv")}
    expected = dict(network_rows=8931, added_rows=2, duplicates=54, self_links=0, prior_nodes=4026,
                    prior_edges=8879, inputs=1, outputs=11, present_inputs=1, present_outputs=10,
                    retained_inputs=1, retained_outputs=8, forward=2082, reverse=1572,
                    retained_nodes=746, retained_edges=3103, weight_rows=0)
    check(summary == expected, "Incorrect full or pruned counts")
    nodes = read(prior / "nodes.tsv")
    check(len(nodes) == len({r["node"] for r in nodes}) == 4026, "Vertex inventory")
    for row in nodes:
        for field, names in [("forward", ref["forward"]), ("reverse", ref["reverse"]), ("retained", ref["nodes"])]:
            check(row[field] == str(row["node"] in names).lower(), f"Incorrect {field} membership")
        check(row["penalty"] == row["weight"] == "", "Spurious node costs")
    m = read(prior / "measurements.tsv")
    check([(r["role"], r["node"], float(r["score"])) for r in m] ==
          [(role, k, v) for role in ("input", "output") for k, v in ref[role + "s"].items()], "Score mapping")
    skipped = {r["node"]: r["status"] for r in m if r["status"] != "retained"}
    check(skipped == {"NFKB": "absent", "NFKB2": "unreachable", "REL": "unreachable"}, "Omission rules")
    x = scores(prior / "inputs.tsv")
    y = scores(prior / "outputs.tsv")
    check(x == ref["inputs"] and list(y.items()) ==
          [(k,v) for k,v in ref["outputs"].items() if k in ref["nodes"]], "Incorrect surviving scores")

    # Pass all eleven printed scores to the upstream reference. Compare its internal order to
    # the actual Java handoff, including order of seeded perturbations in the pinned runtime.
    pkn = pd.read_csv(ppi, index_col=0).sort_values(["source", "target", "mor"])
    additions = pd.DataFrame([("TFF2", 1, "CXCR4"), ("TFF3", 1, "CXCR4")], columns=["source", "mor", "target"])
    direct = li.mt.build_prior_network(pd.concat([pkn, additions]).drop_duplicates(), ref["inputs"],
                                       ref["outputs"], verbose=False)
    handoff = li.mt.build_prior_network(pd.read_table(prior / "network.tsv"), x, y, verbose=False)
    check(set(direct.vertices) == ref["nodes"] and sorted(signed(direct)) == sorted(ref["retained"]),
          "LIANA+ graph differs")
    check(tuple(direct.vertices) == tuple(handoff.vertices) and signed(direct) == signed(handoff),
          "Vertex or edge order changed in solver handoff")
    original = [(s, t) for s, t in ref["display"] if (s, t) not in ref["display_copy"]]
    check(len(original) == 39 and {(s, 1, t) for s, t in original} <= set(signed(handoff)),
          "Displayed links absent from the signed prior")
    # Replay the five available display rows only. They give no counts for the unprinted rows.
    preview = tmp / "preview.tsv"
    with preview.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, list(ref["preview"][0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(ref["preview"])
    jar(["corneto", "graph", "--input", preview, "--profile", "study"], tmp / "display")
    shown = read(tmp / "display/network.tsv")
    check(len(shown) == 5, "Wrong preview length")
    for a, b in zip(shown, ref["preview"], strict=True):
        for col, value in b.items():
            if col in {"source", "target", "source_type", "target_type"}:
                check(a[col] == value, f"Preview {col}")
            else:
                check(float(a[col]) == float(value), f"Preview {col}")

    # Exercise explicit score selection and penalties without alleging the original weights.
    activity, weight = tmp / "acts.csv", tmp / "weights.tsv"
    activity.write_text(",cell_type,tf,activity,fdr\n" + "".join(
        f"{i},Monocyte,{tf},{value},0.05\n" for i, (tf, value) in enumerate(ref["outputs"].items()))
        + "11,Other,RELA,-20,0\n12,Monocyte,CXCR4,1,0\n13,Monocyte,RELB,5,0.05001\n", encoding="utf8")
    w = {"ABL2": .1, "APEX1": .09999, "ATM": 0., "CXCR4": 1., "RELB": .9}
    weight.write_text("node\tweight\n" + "".join(f"{k}\t{v}\n" for k,v in w.items()), encoding="utf8")
    control = tmp / "control"
    jar(prepare + ["--activities", activity, "--weights", weight], control)
    for filename in ("network.tsv", "retained.tsv", "inputs.tsv", "outputs.tsv", "measurements.tsv"):
        check(sha(prior / filename) == sha(control / filename), f"Explicit score discrepancy in {filename}")
    penalties = _weights_to_penalties(w, cutoff=.1, max_penalty=1, min_penalty=.1)
    checked = 0
    for row in read(control / "nodes.tsv"):
        k = row["node"]
        if k in ref["nodes"]:
            check(float(row["penalty"]) == (0. if k in x or k in y else penalties.get(k, 10.)), "Penalty mismatch")
            checked += 1
    check(checked == 746, "Incomplete node cost comparison")
    check(jar(prepare + ["--weights", tmp / "missing"], tmp / "skip", 3) == "skipped", "Missing input status")
    bad = tmp / "invalid.tsv"
    bad.write_text("source\tmor\ttarget\nA\t-1\tB\nA\t1\tB\n", encoding="utf8")
    check(jar(prepare[:-1] + [bad], tmp / "invalid", 2) == "failed", "Opposing signs status")
    return dict(status="PASS", jar_sha256=sha(args.jar), source_sha256=ref["sha256"], runtime=PINS,
                verifier_sha256={p.name:sha(p) for p in [HERE / "verify_atlas.py", HERE / "atlas_reference.py"]},
                tables={f.name: sha(f) for f in prior.glob("*.tsv")}, counts=summary, excluded=skipped,
                printed_rows=ref["preview"], displayed_links=len(original), display_copy=ref["display_copy"],
                direct_order_verified=True, synthetic_penalty_checks=checked, missing_file=3, invalid_signs=2,
                study_fitted=False, gurobi_executed=False,
                limits="Graph and five displayed rows only. Original expression weights and fitted tables unavailable.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.jar = args.jar.resolve()
    check(not args.out.exists(), "Use a new report path")
    if os.environ.get("PYTHONHASHSEED") != "0":
        return subprocess.call([sys.executable, "-s", "-B", __file__, *sys.argv[1:]],
                               env=dict(os.environ, PYTHONHASHSEED="0"))
    try:
        if sys.version_info[:2] != (3, 11) or any(version(k) != v for k,v in PINS.items()):
            raise ImportError("Check Python 3.11 and package versions")
        with TemporaryDirectory() as tmp:
            os.environ.update(MPLCONFIGDIR=tmp, NUMBA_CACHE_DIR=tmp)
            result = run(args, Path(tmp))
    except (URLError, ImportError, PackageNotFoundError, FileNotFoundError, TimeoutError) as err:
        print("SKIP3. Restore the pinned runtime, files and public source access.", err, file=sys.stderr)
        return 3
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2, sort_keys=True, allow_nan=False)
        f.write("\n")
    print("PASS. R046 graph and printed rows verified. Original fits skipped.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (OSError, ValueError, subprocess.SubprocessError) as error:
        print("FAIL2. Check inputs, versions and report destination.", error, file=sys.stderr)
        sys.exit(2)
