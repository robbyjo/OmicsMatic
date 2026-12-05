"""Check a deterministic well-conditioned original LD submatrix against exhaustive causal configurations."""
import argparse
from itertools import combinations
import json
import math
from pathlib import Path

import numpy as np

from original_control import NAMES, PIN, execute, read_table, write


def probabilities(z, ld, cap):
    # NCP 5.7 and prior 0.01 are the original executable defaults. For each causal
    # subset use the determinant lemma and Woodbury form, independently of the C++ solve.
    n = len(z)
    states, weights = [], []
    for k in range(cap + 1):
        for members in combinations(range(n), k):
            idx = list(members)
            reg = np.eye(k) + 5.7 * ld[np.ix_(idx, idx)]
            sign, logdet = np.linalg.slogdet(reg)
            if sign != 1:
                raise ValueError("Selected configuration is not positive definite")
            log_bf = (5.7 * z[idx] @ np.linalg.solve(reg, z[idx]) - logdet) / 2
            weights.append(math.exp(log_bf + k*math.log(0.01) + (n-k)*math.log(0.99)))
            states.append(idx)
    weights = np.array(weights)
    total = weights.sum()
    pips = np.zeros(n)
    hist = np.zeros(cap + 1)
    for idx, weight in zip(states, weights / total):
        pips[idx] += weight
        hist[len(idx)] += weight
    return pips, hist, total


def audit(work, binary):
    root = work / ("caviar-" + PIN) / "CAVIAR-C++/sample_data"
    tables = {key: read_table(root / name) for key,name in NAMES.items()}
    ld = {key: np.array(tables[key + "_ld"], dtype=float) for key in ("gwas", "qtl")}
    diag = {}
    for k, m in ld.items():
        e = np.linalg.eigvalsh(m)
        diag[k] = dict(minimum_eigenvalue=float(e[0]), eigenvalues_below_negative_1e_minus_7=int(sum(e < -1e-7)),
                       maximum_asymmetry=float(np.abs(m-m.T).max()), rank=int(np.linalg.matrix_rank(m)))
    idx = []
    for i in range(len(tables["gwas_z"])):
        new = idx + [i]
        if all(np.linalg.eigvalsh(m[np.ix_(new,new)])[0] >= 0.05 for m in ld.values()):
            idx.append(i)
            if len(idx) == 20:
                break
    dest = work / "positive-control"
    dest.mkdir()
    ids = [tables["gwas_z"][i][0] for i in idx]
    write(dest / "ids.tsv", [[v] for v in ids])
    subset = {}
    for k in ld:
        for ext in ("z", "ld"):
            name = k + "_" + ext
            path = dest / (k + "." + ext)
            table = tables[name]
            rows = [table[i] for i in idx] if ext == "z" else [[table[i][j] for j in idx] for i in idx]
            write(path, rows)
            subset[name] = path
    direct = work / "direct-positive-c2"
    execute(binary, subset, direct, 2)
    pp = {}
    cases = {}
    for num, k in enumerate(("gwas","qtl"),1):
        m = ld[k][np.ix_(idx,idx)]
        z = np.array([float(tables[k+"_z"][i][1]) for i in idx])
        p, h, total = probabilities(z, m, 2)
        pp[k] = p
        rows = read_table(direct / f"ecaviar_{num}_post")[1:]
        if [row[0] for row in rows] != ids:
            raise ValueError("Direct output variant order differs")
        actual = np.array([float(row[2]) for row in rows])
        expected_set = set(np.argsort(-p)[:np.searchsorted(np.cumsum(np.sort(p)[::-1])/sum(p),0.95)+1])
        actual_set = {ids.index(row[0]) for row in read_table(direct / f"ecaviar_{num}_set")}
        cases[k] = dict(minimum_selected_ld_eigenvalue=float(np.linalg.eigvalsh(m)[0]),
                         max_abs_pip_error=float(max(abs(actual-p))),
                         max_abs_histogram_error=float(max(abs(np.loadtxt(direct/f"ecaviar_{num}_hist")-h))),
                         max_abs_normalized_pip_error=float(max(abs([float(row[1]) for row in rows]-p/p.sum()))),
                         relative_evidence_error=float(abs(float((direct/f"ecaviar_{num}.log").read_text())/total-1)),
                         credible_set_membership_identical=expected_set==actual_set)
    prod = pp["gwas"]*pp["qtl"]
    rows = read_table(direct/"ecaviar_col")[1:]
    delta = float(max(abs(np.array([float(row[2]) for row in rows])-prod)))
    norm_delta = float(max(abs(np.array([float(row[1]) for row in rows])-prod/prod.sum())))
    passed = all(c["max_abs_pip_error"] < 1e-6 and c["max_abs_histogram_error"] < 1e-6 and
                 c["max_abs_normalized_pip_error"] < 1e-6 and c["relative_evidence_error"] < 1e-5 and
                 c["credible_set_membership_identical"] for c in cases.values()) and delta < 1e-6 and norm_delta < 1e-6
    return dict(source_locus_ld=diag, selected_variants=len(idx), enumerated_configurations=1+len(idx)+math.comb(len(idx),2),
                selection_rule="In source order, accept a variant only if both candidate LD submatrices have minimum eigenvalue >= 0.05; stop at 20.",
                per_study=cases, max_abs_CLPP_error=delta, max_abs_normalized_CLPP_error=norm_delta,
                independently_agrees_at_printed_precision=bool(passed))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", required=True, type=Path)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    out = audit(args.work.resolve(), args.executable.resolve())
    with args.out.open("x", encoding="utf-8") as stream:
        json.dump(out, stream, indent=2)
        stream.write("\n")
