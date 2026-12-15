"""Compare an OmicsMatic executable to independent seeded scikit-learn fits.

Run this script using the Python environment documented in docs/grnboost2.md.
"""
import argparse
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
import pandas as pd
from sklearn.ensemble import GradientBoostingRegressor

SEED = 427


def synthetic_input():
    rng = np.random.RandomState(922)
    latent = rng.randint(1, 101, size=(96, 4))
    outcome = np.column_stack([
        7 * latent[:, 0] + 2 * latent[:, 1] + rng.randint(0, 7, 96),
        (latent[:, 1] > 50) * 62 + latent[:, 2] + rng.randint(0, 5, 96),
        np.maximum(latent[:, 3], latent[:, 0]) + rng.randint(0, 3, 96),
        rng.randint(1, 101, 96),
    ])
    data = pd.DataFrame(np.column_stack([latent, outcome]),
                        columns=['TF_A', 'TF_B', 'TF_C', 'TF_D', 'Gene_1', 'Gene_2', 'Gene_3', 'Gene_4'],
                        index=[f'Sample{i:03}' for i in range(96)])
    data.index.name = 'sample'
    return data


def independent_models(data, regulators, window):
    """Explicit tree fits, OOB window, and importance extraction without Arboreto."""
    records = []
    sizes = {}
    for target in data.columns:
        predictors = [name for name in data.columns if name in regulators and name != target]
        def monitor(i, model, local_state):
            return i + 1 >= window and np.mean(model.oob_improvement_[i + 1 - window : i + 1]) < 0
        model = GradientBoostingRegressor(n_estimators=5000, learning_rate=0.01, subsample=0.9,
                                          max_features=0.1, random_state=SEED)
        model.fit(data[predictors].values, data[target].values, monitor=monitor)
        sizes[target] = len(model.estimators_)
        for gene, importance in zip(predictors, model.feature_importances_ * sizes[target]):
            if importance > 0:
                records.append((gene, target, importance))
    return pd.DataFrame(records, columns=['TF', 'target', 'importance']), sizes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jar", type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    jar = args.jar.resolve(strict=True)
    with tempfile.TemporaryDirectory() as name:
        path = Path(name)
        frame = synthetic_input()
        matrix = path / "matrix.tsv"
        frame.to_csv(matrix, sep="\t")
        regulators = ["TF_D", "TF_B", "TF_A", "TF_C"]
        tf_path = path / "regulators.txt"
        tf_path.write_text("\n".join(regulators) + "\n", encoding="utf-8")
        cases = [(regulators, 25, None), (regulators, 25, 5), (list(frame.columns), 11, None)]
        checked = 0
        for i, (names, window, limit) in enumerate(cases):
            destination = path / str(i)
            command = [args.java, "-jar", str(jar), "grnboost2", "infer", "--expression", str(matrix),
                       "--cell-id-column", "sample", "--early-stop-window", str(window),
                       "--seed", str(SEED), "--python", sys.executable, "--out", str(destination),
                       "--no-config", "--no-log"]
            if names == regulators:
                command += ["--tf-names", str(tf_path)]
            if limit is not None:
                command += ["--limit", str(limit)]
            subprocess.run(command, check=True)
            expected, _ = independent_models(frame, names, window)
            if limit is not None:
                expected = expected.nlargest(limit, "importance")
            actual = pd.read_csv(destination / "adjacencies.tsv", sep="\t", float_precision="round_trip")
            assert actual["importance"].is_monotonic_decreasing
            expected = expected.set_index(["TF", "target"]).sort_index()
            actual = actual.set_index(["TF", "target"]).sort_index()
            pd.testing.assert_index_equal(actual.index, expected.index)
            np.testing.assert_allclose(actual["importance"], expected["importance"], rtol=1e-12, atol=1e-12)
            checked += len(actual)
        print(f"Verified {checked} edge weights across {len(cases)} configurations.")


if __name__ == "__main__":
    main()
