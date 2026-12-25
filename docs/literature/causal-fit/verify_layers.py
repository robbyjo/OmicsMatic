# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the R046 layer constraints with CORNETO 0.9.1a5, SciPy and saved signal rows."""
import argparse
import collections
import csv
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent


def check(value, message):
    if not value:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def force_cycle():
    """Hold all flows and signals fixed except a single inhibitory feedback edge."""
    import cvxpy as cp
    import liana as li
    import pandas as pd
    from corneto.methods.carnival import _extended_carnival_problem
    from corneto.methods.signflow import create_flow_graph, signflow

    inputs, outputs = {"A": 1.0}, {"C": -2.0}
    links = pd.DataFrame([("A", 1, "B"), ("B", -1, "C"), ("C", -1, "B")],
                         columns=["source", "mor", "target"])
    graph = li.mt.build_prior_network(links, inputs, outputs, verbose=False)
    condition = {"c0": {"A": ("P", 1.0), "C": ("M", -2.0)}}
    original = cp.Problem.solve
    seen = []

    def observe(problem, *args, **kwargs):
        result = original(problem, *args, **kwargs)
        seen.append((problem.status, problem.solver_stats.solver_name))
        return result

    cases = []
    cp.Problem.solve = observe
    try:
        for dag, reverse, expected in [(True, 1, "infeasible"), (False, 1, "optimal"), (True, 0, "optimal")]:
            if dag:
                problem, augmented = _extended_carnival_problem(graph, inputs, outputs, edge_penalty=.2)
            else:
                augmented = create_flow_graph(graph, condition)
                problem = signflow(augmented, condition, dag=False, l0_penalty_edges=.2, flow_implies_signal=False)
            variables = problem.symbols
            signals = {("A", "B"): 1, ("B", "C"): -1, ("C", "B"): reverse, ("_s", "_pert_c0"): 1,
                       ("_pert_c0", "A"): 1, ("C", "_meas_c0"): 1, ("_meas_c0", "_t"): 0,
                       ("", "_s"): 1, ("_t", ""): 0}
            for i, (u, v) in enumerate(augmented.edges):
                key = next(iter(u), ""), next(iter(v), "")
                signal = signals.pop(key)
                problem += variables["_flow"][i] == (.004 if key == ("B", "C") else .002)
                problem += variables["reaction_sends_activation_c0"][i] == max(signal, 0)
                problem += variables["reaction_sends_inhibition_c0"][i] == max(-signal, 0)
            check(not signals, "Missing augmented links")
            seen.clear()
            problem.solve(solver="scipy", scipy_options={"mip_rel_gap": 0.0})
            check(seen == [(expected, "SCIPY")], f"Unexpected solver outcome {dag}, {reverse}, {seen}")
            cases.append(dict(dag=dag, reverse_signal=reverse, reverse_flow=.002, status=seen[0][0]))
    finally:
        cp.Problem.solve = original
    return cases


def read(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def invoke(args, *options, dest, expected=0):
    cmd = [args.java, "-jar", args.jar, "causal-fit", *options, "--out", dest, "--no-log", "--no-config"]
    result = subprocess.run(cmd, cwd=dest.parent, capture_output=True, timeout=400)
    check(result.returncode == expected, (result.returncode, result.stderr[-800:]))
    status = json.loads((dest / "analysis-status.json").read_bytes())
    check(status["exit_code"] == expected, "Unexpected exit code in diagnostics")
    warning = (dest / "WARNINGS.md").read_text(encoding="utf8")
    if expected:
        check(set(p.name for p in dest.iterdir()) == {"analysis-status.json", "manifest.yaml", "WARNINGS.md"},
              "Partial tables escaped a failed run")
        check(("SKIP3" if expected == 3 else "FAIL2") in warning, "Missing action")
    return warning


def layers(args, work, label):
    import networkx as nx

    fit = work / "fit"
    fits = fit / "fits.tsv"
    standalone = work / "layers"
    warning = invoke(args, "layers", "--fits", fits, dest=standalone)
    check("Exported signals only" in warning, "Missing scope warning")
    name = "signal-layers.tsv"
    check(sha(fit / name) == sha(standalone / name), "Standalone replay differs")
    for path in (fit, standalone):
        manifest = (path / "manifest.yaml").read_text(encoding="utf8")
        check("signal_layers_verified: true" in manifest, "No layer evidence")
        check(("flow_bounds_verified: true" in manifest) == (path == fit), "Wrong scope")
    by_seed, observed = collections.defaultdict(list), collections.defaultdict(dict)
    for row in read(fits):
        by_seed[int(row["seed"])].append(row)
    for row in read(fit / name):
        current = observed[int(row["seed"])]
        key = row["node"]
        check(key not in current, "Repeated layer")
        current[key] = tuple(int(row[k]) for k in ("state", "layer", "incoming", "outgoing")) + (row["artificial"],)
    check(set(by_seed) == set(observed) == set(range(100)), "Missing seeds")
    depths = collections.Counter()
    for seed, rows in by_seed.items():
        graph = nx.DiGraph()
        states = {}
        for row in rows:
            for side in ["source", "target"]:
                vertex = row[side]
                if vertex:
                    sign = round(float(row[side + "_pred_val"]))
                    check(states.setdefault(vertex, sign) == sign, "Inconsistent states")
                    graph.add_node(vertex)
            if row["source"] and row["target"]:
                graph.add_edge(row["source"], row["target"])
        check(nx.is_directed_acyclic_graph(graph), "Unexpected cycle in original fit")
        # NetworkX computes the longest path on each induced ancestor graph independently.
        expected = {v: (states[v], nx.dag_longest_path_length(graph.subgraph(nx.ancestors(graph, v) | {v})),
                        graph.in_degree(v), graph.out_degree(v), str(v.startswith("_")).lower()) for v in graph}
        check(expected == observed[seed], f"Layer mismatch for {label}, seed {seed}")
        depths[str(nx.dag_longest_path_length(graph))] += 1
    return dict(seeds=len(by_seed), nodes=sum(map(len, observed.values())), rows=sum(map(len, by_seed.values())),
                max_layer_frequencies=dict(depths), layers_sha256=sha(fit / name), signals_sha256=sha(fits))


def cyclic_prior(args, root):
    work = root / "feedback"
    work.mkdir()
    files = {"network": "source\tmor\ttarget\nA\t1\tB\nB\t-1\tC\nC\t-1\tB\n",
             "inputs": "node\tscore\nA\t1\n", "outputs": "node\tscore\nC\t-2\n",
             "weights": "node\tweight\nB\t0.1\n"}
    options = ["run", "--solver", "scipy", "--python", args.python]
    for name, text in files.items():
        path = work / name
        path.write_text(text, encoding="utf8")
        options.extend(["--" + name, path])
    invoke(args, *options, dest=work / "fit")
    summary = layers(args, work, "feedback")
    valid = work / "fit" / "fits.tsv"
    rows = read(valid)
    check(summary["rows"] == 600 and all((r["source"], r["target"]) != ("C", "B") for r in rows),
          "Unexpected feedback signal")
    # Keep the first 99 fits unchanged. The return signal agrees with both node signs.
    bad = work / "cyclic.tsv"
    with bad.open("x", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
        writer.writerow(dict(source="C", source_type="unmeasured", source_weight=0, source_pred_val=-1,
                             target="B", target_type="unmeasured", target_weight=0, target_pred_val=1,
                             edge_type=-1, edge_pred_val=1, seed=99))
    warning = invoke(args, "layers", "--fits", bad, dest=work / "reject", expected=2)
    check("cycle in selected signals at seed 99" in warning, "Missing offending seed")
    invoke(args, "layers", "--fits", work / "missing", dest=work / "skip", expected=3)
    return summary


def main():
    from importlib.metadata import version

    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--jar", type=Path, required=True)
    ap.add_argument("--java", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.python = Path(sys.executable).resolve()
    args.jar, args.java = args.jar.resolve(), args.java.resolve()
    check(not args.out.exists(), "Choose a new JSON report")
    if not args.jar.is_file() or not args.java.is_file():
        raise FileNotFoundError("Set --jar and --java to readable local files")
    os.environ.pop("GRB_LICENSE_FILE", None)
    sys.modules["gurobipy"] = None
    versions = {p["package"]: p["version"] for p in json.loads((HERE / "REPLAY.json").read_bytes())["runtime"]}
    versions.pop("python")
    versions["networkx"] = "3.1"
    if sys.version_info[:2] != (3, 11) or any(version(k) != v for k, v in versions.items()):
        raise ImportError("Restore the pinned CPython 3.11 environment")
    with tempfile.TemporaryDirectory() as scratch:
        root = Path(scratch)
        os.environ.update(MPLCONFIGDIR=scratch, NUMBA_CACHE_DIR=scratch, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
        controls = force_cycle()
        print("CORNETO controls passed", flush=True)
        runpy.run_path(str(HERE / "verify.py"))["run"](argparse.Namespace(
            python=args.python, jar=args.jar, java=args.java, out=root / "upstream.json"), root)
        comparison = json.loads((root / "upstream.json").read_bytes())
        print("Direct LIANA+ and exhaustive comparison passed", flush=True)
        series = {"branches": layers(args, root, "branches"),
                  "crossing": layers(args, root / "crossing", "crossing"),
                  "cyclic_prior": cyclic_prior(args, root)}
        check(sha(args.jar) == comparison.pop("jar_sha256"), "JAR changed during verification")
        report = dict(jar_sha256=sha(args.jar), versions=versions, upstream=comparison, controls=controls,
                      series=series, bad_seed=99, bad_exit=2, missing_exit=3, gurobi_executed=False,
                      original_fits_recovered=False, sources={p: sha(HERE / p) for p in
                      ["requirements.txt", "REPLAY.json", "verify.py", "exhaustive.py", "verify_layers.py"]})
    with args.out.open("x", encoding="utf8") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print("PASS. Checked three series of 100 synthetic fits and the forced return-flow cases.")


if __name__ == "__main__":
    try:
        main()
    except (ImportError, FileNotFoundError) as exc:
        print("SKIP3. Restore the missing input or pinned packages.", exc, file=sys.stderr)
        sys.exit(3)
    except (ValueError, OSError, KeyError, RuntimeError, subprocess.SubprocessError) as exc:
        print("FAIL2. Check the graph, software versions and solver results.", exc, file=sys.stderr)
        sys.exit(2)
