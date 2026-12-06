"""Exercise original KIN report boundaries on controlled saved HMM intermediates."""
import argparse
import csv
from itertools import combinations
import json
from pathlib import Path
import os
import subprocess
import sys

import numpy as np

RELS = ["un", "deg5", "deg4", "deg3", "gr", "hsib", "avu", "sib", "pc", "id"]
REPORTS = ["relatable_allLikelihoods_fil0.csv", "IBDadded.csv", "KIN_results.csv"]


def create(root, winners, case):
    samples = ["A", "B"] if len(winners) == 1 else ["A", "B", "C"]
    pairs = ["_._".join(pair) for pair in combinations(samples, 2)]
    root.mkdir()
    (root / "targets.txt").write_text("\n".join(samples) + "\n")
    (root / "likfiles").mkdir()
    for pair, winner in zip(pairs, winners):
        scores = -np.arange(41., 51.)
        scores[RELS.index(winner)] = -1.0
        if winner == "pc":
            scores[7] = -2.1234567890123
        if case == "tie":
            scores[0] = scores[3] = -3
        if case == "unsupported":
            scores[:] = -np.inf
        np.savetxt(root / "likfiles" / (pair + ".csv"), scores, delimiter=",")
        for name in RELS:
            for folder, matrix in [("gammafiles", [[0.2, 0.7, 0.1], [0.75, 0.24, 0.01], [0.4, 0.4, 0.2]]),
                                   ("resfiles", [1., 0.5, 1.] if case == "no-ibd1" else [0.75, 1., 0.75])]:
                location = root / folder / ("pw_" + pair)
                location.mkdir(parents=True, exist_ok=True)
                if case == "unsupported":
                    matrix = np.full(np.shape(matrix), -9.0)
                np.savetxt(location / ("rel_" + name + ".csv"), matrix, delimiter=",")
    return pairs


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    args.out.mkdir()
    results = {}
    for name, winners in {"first-only": ["pc"], "mixed": ["pc", "un", "gr"], "no-ibd1": ["sib"],
                          "tie": ["pc"], "unsupported": ["un"]}.items():
        path = args.out / name
        pairs = create(path, winners, name)
        seeds = (0, 1, 2, 3, 4, 5) if name in ("tie", "unsupported") else (0,)
        observed = []
        for seed in seeds:
            env = dict(os.environ, PYTHONHASHSEED=str(seed))
            program = "from KIN.hmm_scripts.helpers import hmm_results; from KIN.hmm_scripts.constants import RELS; import sys; hmm_results(sys.argv[1]+'/',sys.argv[2:],RELS)"
            proc = subprocess.run([sys.executable, "-c", program, str(path), *pairs], env=env, capture_output=True, text=True)
            if proc.returncode:
                raise RuntimeError(proc.stderr)
            with (path / REPORTS[2]).open() as stream:
                rows = list(csv.DictReader(stream, delimiter="\t"))
            observed.append(dict(hash_seed=seed, rows=rows))
        results[name] = observed
    with (args.out / "edge-originals.json").open("x") as out:
        json.dump(results, out, indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
