# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify two-reduction WNN against Seurat and an independent exhaustive calculation."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys

FILES = ("weights", "neighbors", "wknn", "wsnn")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def load(directory):
    tables = {}
    for name in FILES:
        data = {}
        for row in rows(directory / (name + ".tsv")):
            key = row.pop("cell")
            if name == "neighbors":
                key = (key, int(row.pop("rank")), row.pop("neighbor"))
            elif name != "weights":
                key = (key, row.pop("neighbor"))
            require(key not in data, f"Duplicate key in {name}")
            data[key] = {k: float(v) for k, v in row.items()}
        require(data, f"Empty {name}")
        tables[name] = data
    return tables


def reference(directory, case):
    # Independent exact search with dense pairwise distances for bounded controls only.
    raw = case == "raw"
    k, size, scale, prune = (8, 25, 1.4, .2) if raw else (20, 200, 1., 1/15)
    ids = [r["cell"] for r in rows(directory / "first.tsv")]
    n = len(ids)
    require(len(set(ids)) == n and size <= n <= 1024, "Check control size")
    indexes = range(n)
    inputs = []
    for side in ("first", "second"):
        matrix = []
        omit = (side == "second" and case in ("p187", "liver"))
        for row in rows(directory / (side + ".tsv")):
            require(row.pop("cell") == ids[len(matrix)], "Mismatched control cells")
            v = list(map(float, row.values()))[int(omit):]
            norm = 1 if raw else math.hypot(*v)
            matrix.append([a / norm for a in v])
        dist = [[math.dist(a, b) for b in matrix] for a in matrix]
        ranks = [sorted(indexes, key=d.__getitem__)[:size] for d in dist]
        sets = [set(row[:k]) for row in ranks]
        nearest = [d[row[1]] for d, row in zip(dist, ranks)]
        width = []
        for i in indexes:
            positive = sorted((len(sets[i] & sets[j]), j) for j in indexes if sets[i] & sets[j])
            cutoff = positive[min(len(positive), k)-1][0]
            pool = [max(0, dist[i][j]-nearest[i]) for v, j in positive if v <= cutoff]
            far = sorted(pool, reverse=True)[:k]
            width.append(scale * math.fsum(far)/len(far))
        inputs.append((matrix, dist, ranks, nearest, width))
    result = {key: {} for key in FILES}
    selected = []
    for i, cell in enumerate(ids):
        strengths, affinity = [], {}
        for m, (matrix, dist, ranks, nearest, width) in enumerate(inputs):
            kernels = []
            for neighbor_ranks in (ranks, inputs[1-m][2]):
                pred = [math.fsum(col)/(k-1) for col in zip(*(matrix[j] for j in neighbor_ranks[i][1:k]))]
                residual = max(0, math.dist(pred, matrix[i])-nearest[i])
                kernels.append(math.exp(-residual/width[i]))
            strengths.append(math.exp(min(200, kernels[0]/(kernels[1]+.0001))))
        a, b = (s/sum(strengths) for s in strengths)
        result["weights"][cell] = dict(first=a, second=b, nearest_first=inputs[0][3][i],
                                       nearest_second=inputs[1][3][i], sigma_first=inputs[0][4][i],
                                       sigma_second=inputs[1][4][i])
        for m in inputs:
            affinity.update(dict.fromkeys(m[2][i][1:]))
        for j in affinity:
            affinity[j] = sum(w * math.exp(-max(0, d[i][j]-offset[i])/sigma[i])
                              for w, (_, d, _, offset, sigma) in zip((a, b), inputs))
        best = sorted(affinity, key=affinity.get, reverse=True)[:k]
        selected.append(set(best))
        for r, j in enumerate(best, 1):
            result["neighbors"][cell, r, ids[j]] = dict(distance=math.sqrt(max(0, (1-affinity[j])/2)))
    for i in indexes:
        for j in indexes:
            if i == j or i in selected[j] or j in selected[i]:
                result["wknn"][ids[i], ids[j]] = dict(weight=1.)
            jac = len(selected[i] & selected[j]) / len(selected[i] | selected[j])
            if jac and jac >= prune:
                result["wsnn"][ids[i], ids[j]] = dict(weight=jac)
    return result


def compare(expected, observed):
    checks = {}
    for name in FILES:
        x, y = expected[name], observed[name]
        require(x.keys() == y.keys(), f"{name} cell, rank or edge keys differ ({len(x.keys() ^ y.keys())})")
        max_error = 0
        for key, values in x.items():
            require(values.keys() == y[key].keys(), "Column mismatch in " + name)
            for field, value in values.items():
                target = y[key][field]
                # A difference of machine epsilon at similarity 1 can become ~1e-8 after sqrt.
                tol = 3e-8 if field == "distance" else 1e-10
                require(math.isfinite(target) and math.isclose(value, target, rel_tol=1e-10, abs_tol=tol),
                        f"{name} {field} mismatch: {value} vs {target}")
                max_error = max(max_error, abs(value-target))
        checks[name] = dict(rows=len(x), max_absolute_error=max_error)
    return checks


def validate(args):
    jar = args.jar.resolve()
    before = sha(jar)
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    script = Path(__file__).with_name("reference.R").resolve()
    sources = root / "reference"
    cmd = [args.rscript, "--vanilla", script, sources]
    cases = ["p082", "p187", "raw"]
    if args.liver:
        cases.append("liver")
        cmd.extend(path.resolve() for path in args.liver)
    subprocess.run(cmd, check=True)
    smooth = (sources / "smooth-error.txt").read_text(encoding="utf-8")
    require("rowSums" in smooth, "Check reference smoothing behavior")
    results = {}
    for case in cases:
        data = sources / case
        r = load(data)
        exact = reference(data, case)
        nr, ne = r["neighbors"], exact["neighbors"]
        r_edges = {(i, j) for i, _, j in nr}
        e_edges = {(i, j) for i, _, j in ne}
        results[case] = report = dict(
            inputs={p.name: sha(p) for p in sorted(data.glob("*.tsv"))},
            cells=len(r["weights"]), neighbors=len(nr), changed_positions=len(nr.keys()-ne.keys()),
            changed_edges=len(r_edges-e_edges), common_edges=len(r_edges & e_edges),
            max_search_weight_difference=max(abs(row["first"]-exact["weights"][cell]["first"])
                                             for cell, row in r["weights"].items()))
        for mode, target in (("supplied", r), ("exact", exact)):
            dest = root / (case + "-" + mode)
            command = [args.java, "-jar", jar, "seurat-groups", "wnn", "--first", data / "first.tsv",
                       "--second", data / "second.tsv", "--out", dest]
            if case in ("p187", "liver"):
                command.extend(["--first-dims", "1:50", "--second-dims", "2:50"])
            elif case == "p082":
                command.extend(["--first-dims", "1:30", "--second-dims", "1:18"])
            elif case == "raw":
                command.extend(["--k", "8", "--range", "25", "--l2", "false", "--sd-scale", "1.4", "--prune", ".2"])
            if mode == "supplied":
                for key in ("first-knn", "second-knn"):
                    command.extend(["--" + key, data / (key + ".tsv")])
            subprocess.run(command, check=True)
            status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
            require(status["exit_code"] == 0 and (dest / "WARNINGS.md").is_file(), "Missing status")
            report[mode] = compare(target, load(dest))
            report[mode + "_files"] = {p.name: sha(p) for p in sorted(dest.glob("*.tsv"))}
        print(case, report["cells"], report["neighbors"], report["changed_positions"], report["changed_edges"])
    require(before == sha(jar), "The executable changed during validation")
    result = dict(jar_sha256=before, verifier_sha256=sha(Path(__file__)), reference_sha256=sha(script),
                  seurat_version="5.6.0", smooth_error=smooth.strip(), checks=results)
    with (root / "comparison.json").open("x", encoding="utf-8") as stream:
        json.dump(result, stream, ensure_ascii=False, sort_keys=True, allow_nan=False, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--jar", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--liver", nargs=2, type=Path, metavar=("RNA", "ATAC"))
    try:
        validate(parser.parse_args())
    except (FileNotFoundError, subprocess.CalledProcessError) as exc:
        if getattr(exc, "returncode", 3) == 3:
            print(f"SKIP3. Restore Java, JAR, Seurat 5.6.0, Rscript and selected inputs. {exc}", file=sys.stderr)
            sys.exit(3)
        print(f"FAIL2. Review process output and retry with a new folder. {exc}", file=sys.stderr)
        sys.exit(2)
    except (ArithmeticError, KeyError, ValueError, OSError) as exc:
        print(f"FAIL2. Check versions and data before retrying in a new directory. {exc}", file=sys.stderr)
        sys.exit(2)
