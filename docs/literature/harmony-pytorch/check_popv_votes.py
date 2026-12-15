"""Compare the packaged popV voting operation with scikit-learn on supplied sparse reference distances."""
import argparse
import csv
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse import csr_matrix
from sklearn.neighbors import KNeighborsClassifier


def table(path, header, records):
    with path.open("w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(records)


def main(jar, output, java):
    output.mkdir(parents=True, exist_ok=False)
    rng = np.random.RandomState(193)
    n, q, candidates = 31, 63, 15
    levels = ["unused", "T", "myeloid", "B", "epithelial", "NK"]
    y = np.array([1 + (i % 5) for i in range(n)])
    table(output / "levels.tsv", ["label"], [[name] for name in levels])
    table(output / "reference.tsv", ["cell", "label"], [(f"r{i}", levels[y[i]]) for i in range(n)])
    # Keep the original stored order for distance ties. Include explicitly stored zero edges.
    indices = np.array([rng.choice(n, candidates, replace=False) for _ in range(q)])
    distances = rng.randint(0, 9, size=(q, candidates)).astype(np.float64) / 4
    graph = csr_matrix((distances.ravel(), indices.ravel(), np.arange(q + 1) * candidates), shape=(q,n))
    table(output / "neighbors.tsv", ["cell","reference_cell","distance"],
          ((f"q{i}", f"r{j}", d) for i in range(q) for j,d in zip(indices[i], distances[i])))
    # sklearn 1.2 validates stored distances even though the query graph is supplied.
    # Explicit zero diagonals provide a valid training graph in both tested editions.
    ref_indices = np.arange(n)
    reference_graph = csr_matrix((np.zeros(n), (ref_indices, ref_indices)), shape=(n, n))
    for weights in ("uniform", "distance"):
        model = KNeighborsClassifier(metric="precomputed", weights=weights)
        model.fit(reference_graph, y)
        expected = model.predict(graph)
        probabilities = model.predict_proba(graph).max(axis=1)
        target = output / weights
        subprocess.run([java,"-jar",str(jar),"harmony-pytorch","popv-vote","--reference",str(output/"reference.tsv"),
                        "--levels",str(output/"levels.tsv"),"--neighbors",str(output/"neighbors.tsv"),
                        "--weights",weights,"--out",str(target),"--no-config","--no-log"],check=True)
        with (target/"predictions.tsv").open(encoding="utf-8",newline="") as stream:
            rows = list(csv.DictReader(stream, delimiter="\t"))
        assert [row["cell"] for row in rows] == [f"q{i}" for i in range(q)]
        assert [row["prediction"] for row in rows] == [levels[index] for index in expected]
        errors = np.abs(np.array([float(row["probability"]) for row in rows])-probabilities)
        assert errors.max() <= 1e-12
        print(f"{weights}: {q} matching predictions, maximum probability error {errors.max():.5g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jar", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--java", default="java")
    args = parser.parse_args()
    main(args.jar.resolve(), args.out.resolve(), args.java)
