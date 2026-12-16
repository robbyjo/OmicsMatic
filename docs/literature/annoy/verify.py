"""Check the R021 bridge and unrounded transfer against pinned, isolated ISS-Patcher functions."""

import argparse
import ast
import csv
import hashlib
from importlib.metadata import version
import json
from pathlib import Path
import subprocess
import sys
from types import SimpleNamespace

import annoy
import numpy as np
import scipy.sparse

SOURCE_SHA = "d169f448c186efeafd14a2268082baf7ed9d6ffbc2e2649e2f6d19274de96609"
COMMIT = "686991c272486dfe43d0bc078d98ac2174aeb55b"


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def original_functions(path):
    # Keep only the three unmodified function declarations used by this fixture.
    # No execution of module imports, unrelated code or a modified source file.
    src = path.read_bytes()
    if hashlib.sha256(src).hexdigest() != SOURCE_SHA:
        raise ValueError("Restore the exact ISS-Patcher file documented in annoy.md")
    names = {"get_knn_indices", "ckdout_to_sparse", "get_pbs_X"}
    nodes = [node for node in ast.parse(src).body
             if isinstance(node, ast.FunctionDef) and node.name in names]
    assert {node.name for node in nodes} == names
    env = dict(np=np, scipy=scipy, annoy=annoy)
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"), env)
    return SimpleNamespace(**{key: env[key] for key in names})


def write(path, labels, matrix, names):
    with path.open("x", encoding="utf-8", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow(["cell", *names])
        writer.writerows([[key, *row] for key, row in zip(labels, matrix, strict=True)])


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def invoke(args, name, operation, folder, *options, code=0, python=sys.executable):
    out = args.work / name
    cmd = [args.java, "-jar", args.jar, "annoy", operation,
           "--reference", folder / "reference.tsv", "--query", folder / "query.tsv",
           "--python", python, "--out", out, *options, "--no-config", "--no-log"]
    p = subprocess.run(cmd, encoding="utf-8", capture_output=True, cwd=args.work, timeout=120)
    assert p.returncode == code, (cmd, p.stdout, p.stderr)
    status = json.loads((out / "analysis-status.json").read_text(encoding="utf-8"))
    assert status["exit_code"] == code
    for temporary in ("hits.tsv", "reference.bin", "query.bin", "work"):
        assert not (out / temporary).exists()
    message = {3: "SKIP3", 2: "FAIL2", 0: "approximate neighbors"}[code]
    assert message in p.stderr and message in (out / "WARNINGS.md").read_text(encoding="utf-8")
    assert (out / "neighbors.tsv").exists() == (code == 0)
    assert (out / "imputed.tsv").exists() == (code == 0 and operation == "impute")
    if code == 0:
        runtime, = read(out / "runtime.tsv")
        assert runtime["annoy"] == "1.17.3"
        assert runtime["extension_sha256"] == sha(Path(annoy.annoylib.__file__))
    return out


def labels(prefix, n):
    return ["007", "NA", "café"] + [prefix + str(i) for i in range(3, n)]


def check(args, source, paper):
    # Small enough that each leaf can hold every reference in the 155-feature fixture.
    # The second fixture uses multiple levels of splitting and a serial build.
    n, q, d, k = (72, 8, 155, 15) if paper else (701, 25, 12, 9)
    rng = np.random.default_rng(8240 + n)
    ref = rng.normal(size=(n, d)).astype(np.float32)
    query = rng.normal(size=(q, d)).astype(np.float32)
    query[0] = ref[0]
    if paper:
        ref[1] = ref[0]  # equal distances, distinct cell identifiers
    ref_ids, query_ids = labels("ref-", n), labels("iss-", q)
    name = "panel" if paper else "split"
    folder = args.work / (name + "-inputs")
    folder.mkdir()
    columns = [f"x{i}" for i in range(d)]
    write(folder / "reference.tsv", ref_ids, ref, columns)
    write(folder / "query.tsv", query_ids, query, columns)
    if paper:
        distances, indices = source.get_knn_indices(query, ref)
        counts = rng.integers(0, 128, size=(n, 7), dtype=np.int32)
        counts[:, 0] = 2_147_483_647
        genes = ["absent-" + str(j) for j in range(counts.shape[1])]
        write(folder / "counts.tsv", ref_ids[::-1], counts[::-1], genes)
        out = invoke(args, name, "impute", folder, "--counts", folder / "counts.tsv")
        _, weights = source.ckdout_to_sparse((distances, indices), (q, n))
        model = SimpleNamespace(X=scipy.sparse.csr_matrix(counts))
        transfer = source.get_pbs_X(model, weights, round_counts=False).toarray()
        rows = read(out / "imputed.tsv")
        assert list(rows[0]) == ["cell", *genes] and [r["cell"] for r in rows] == query_ids
        actual = np.array([[float(r[g]) for g in genes] for r in rows])
        expected = counts[indices].mean(axis=1)
        np.testing.assert_array_equal(actual, expected)
        np.testing.assert_allclose(actual, transfer, rtol=2e-7, atol=0)
        absolute = np.abs(transfer-actual)
        transfer_error = float(np.max(absolute / np.maximum(actual, 1)))
        invoke(args, "skip", "neighbors", folder, python=folder / "missing", code=3)
        invoke(args, "fail", "neighbors", folder, "--k", str(n+1), code=2)
    else:
        index = annoy.AnnoyIndex(d, metric="euclidean")
        for i, row in enumerate(ref):
            index.add_item(i, row)
        index.build(10, n_jobs=1)
        pairs = [index.get_nns_by_vector(row, k, include_distances=True) for row in query]
        indices, distances = map(np.asarray, zip(*pairs))
        out = invoke(args, name, "neighbors", folder, "--k", str(k), "--jobs", "1")

    rows = read(out / "neighbors.tsv")
    assert len(rows) == q*k
    for pos, row in enumerate(rows):
        i, rank = divmod(pos, k)
        assert row["query"] == query_ids[i] and int(row["rank"]) == rank+1
        assert row["reference"] == ref_ids[indices[i, rank]]
        assert float(row["distance"]) == distances[i, rank]
    exact = np.linalg.norm(query[:, None, :].astype(float) - ref[None, :, :], axis=-1)
    checked = np.take_along_axis(exact, indices, axis=1)
    np.testing.assert_allclose(distances, checked, rtol=2e-6, atol=0)
    top = np.argsort(exact, axis=1, kind="stable")[:, :k]
    overlap = sum(len(set(a) & set(b)) for a, b in zip(top, indices))
    if paper:
        assert overlap == q*k
    summary = dict(references=n, queries=q, dimensions=d, k=k, matches_to_provider=q*k,
                   exact_top_k_overlap=overlap, max_abs_euclidean_error=float(np.max(np.abs(distances-checked))),
                   neighbors_sha256=sha(out / "neighbors.tsv"))
    if paper:
        summary.update(transfer_values_checked=actual.size, transfer_max_relative_error=transfer_error,
                       max_abs_ordinary_count_error=float(absolute[:, 1:].max()),
                       max_abs_int32_limit_error=float(absolute[:, 0].max()),
                       imputed_sha256=sha(out / "imputed.tsv"))
    return summary


def main():
    if not __debug__:
        raise ValueError("Use Python without optimization")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", required=True)
    for key in ("jar", "source", "work", "receipt"):
        parser.add_argument("--" + key, type=lambda x: Path(x).resolve(), required=True)
    args = parser.parse_args()
    if Path(args.java).is_file():
        args.java = str(Path(args.java).resolve())
    if args.receipt.exists():
        raise FileExistsError(args.receipt)
    assert version("annoy") == "1.17.3"
    original = original_functions(args.source)
    args.work.mkdir(parents=True)
    jar_hash = sha(args.jar)
    result = dict(jar_sha256=jar_hash, verifier_sha256=sha(Path(__file__)),
                  python=sys.version.split()[0], versions={p: version(p) for p in ("annoy", "numpy", "scipy")},
                  annoy_extension_sha256=sha(Path(annoy.annoylib.__file__)),
                  iss_patcher_commit=COMMIT, iss_patcher_sha256=SOURCE_SHA,
                  panel=check(args, original, True), split=check(args, original, False),
                  missing_python=3, insufficient_references=2)
    assert sha(args.jar) == jar_hash
    with args.receipt.open("x", encoding="utf-8") as f:
        print(json.dumps(result, indent=2), file=f)
    print(json.dumps(result))


if __name__ == "__main__":
    main()
