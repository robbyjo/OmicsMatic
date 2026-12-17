"""Compare native ForceAtlas2 against the original fa2 0.3.5 Python implementation."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile

import numpy as np
import scipy
from scipy.sparse import csr_matrix

SHA256 = "9a12e0a7dc228999c605beaae751424ec4a4f60281f44683c0744a72fc9141ef"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def reference(archive, work):
    if sha(archive) != SHA256:
        raise ValueError("Supply the original fa2 0.3.5 PyPI source archive")
    module = work / "fa2"
    module.mkdir()
    with tarfile.open(archive, "r:gz") as release:
        for name in ("__init__.py", "forceatlas2.py", "fa2util.py"):
            member = release.getmember(f"fa2-0.3.5/fa2/{name}")
            if not member.isfile():
                raise ValueError(f"Expected a regular source member {name}")
            (module / name).write_bytes(release.extractfile(member).read())
    sys.path.insert(0, str(work.resolve()))
    from fa2 import ForceAtlas2
    return ForceAtlas2(verbose=False, barnesHutOptimize=True, barnesHutTheta=1.2,
                       scalingRatio=2.0, gravity=1.0, jitterTolerance=1.0,
                       edgeWeightInfluence=1.0, outboundAttractionDistribution=False,
                       strongGravityMode=False, linLogMode=False, adjustSizes=False,
                       multiThreaded=False)


def invoke(opt, name, cells, edges, steps, code):
    out = opt.work / name
    command = [opt.java, "-jar", opt.jar, "forceatlas2", "embed", "--cells", cells,
               "--edges", edges, "--out", out, "--no-config", "--no-log"]
    if steps != 500:
        command.extend(["--iterations", str(steps)])
    result = subprocess.run(command, capture_output=True, text=True, timeout=120)
    assert result.returncode == code, (result.returncode, result.stdout, result.stderr)
    status = json.loads((out / "analysis-status.json").read_text())["status"]
    if code:
        notice = {2: "FAIL2", 3: "SKIP3"}[code]
        assert status == {2: "failed", 3: "skipped"}[code]
        assert notice in result.stderr and notice in (out / "WARNINGS.md").read_text()
        assert not (out / "embedding.tsv").exists()
        return None
    assert status == ("completed-with-warnings" if name.startswith("coincident") else "completed")
    with (out / "embedding.tsv").open(encoding="utf8", newline="") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
        assert [r["cell"] for r in rows] == [f"C{i}" for i in range(len(rows))]
        return np.array([[float(r["FA1"]), float(r["FA2"])] for r in rows])


def fixture(opt, label, n, duplicates):
    rng = np.random.default_rng(n)
    coords = rng.normal(size=(n, 2))
    if duplicates:
        coords[:3, :] = 0
    adj = np.zeros((n, n))
    connected = n - int(duplicates)
    for i in range(connected):
        for lag in (1, 2, 5):
            j = (i + lag) % connected
            adj[i, j] = adj[j, i] = rng.uniform(.05, 1)
    cells, edges = (opt.work / f"{label}-{field}.tsv" for field in ("cells", "edges"))
    with cells.open("w", encoding="utf8", newline="") as stream:
        stream.write("cell\tpc1\tpc2\n")
        for i, (x, y) in enumerate(coords):
            stream.write(f"C{i}\t{x}\t{y}\n")
    # Feed shuffled, reversed pairs to Java and a sorted symmetric CSR to fa2.
    index = np.argwhere(np.triu(adj) > 0)
    rng.shuffle(index)
    with edges.open("w", encoding="utf8", newline="") as stream:
        stream.write("source\ttarget\tweight\n")
        for i, j in index:
            stream.write(f"C{j}\tC{i}\t{adj[i,j]}\n")
    return cells, edges, coords, csr_matrix(adj)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable comparisons")
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "source", "work", "receipt"):
        parser.add_argument("--"+name, type=Path, required=True)
    opt = parser.parse_args()
    opt.work.mkdir()
    fa = reference(opt.source, opt.work)
    cases = []
    for label, n, steps in (("weighted", 24, [1, 25, 500]), ("coincident", 15, [15])):
        cells, edges, coords, adj = fixture(opt, label, n, label == "coincident")
        for iteration in steps:
            expected = np.asarray(fa.forceatlas2(adj, pos=coords.copy(), iterations=iteration))
            result = invoke(opt, label+str(iteration), cells, edges, iteration, 0)
            assert result.shape == expected.shape and np.isfinite(result).all()
            error = float(np.max(np.abs(result - expected)))
            assert error < 1e-9, (label, iteration, error)
            cases.append(dict(fixture=label, cells=n, edges=adj.nnz//2, iterations=iteration,
                              cells_sha256=sha(cells), edges_sha256=sha(edges), max_abs_error=error))
    invoke(opt, "missing", opt.work / "absent.tsv", edges, 2, 3)
    invalid = opt.work / "invalid.tsv"
    invalid.write_text("source\ttarget\tweight\nC1\tC0\t0.4\nC0\tC1\t0.4\n")
    invoke(opt, "duplicate", cells, invalid, 2, 2)
    receipt = dict(jar_sha256=sha(opt.jar), reference_sha256=SHA256, numpy=np.__version__,
                   scipy=scipy.__version__, cases=cases, missing_exit=3, duplicate_exit=2,
                   scope="Synthetic graph embeddings against uncompiled fa2 0.3.5")
    with opt.receipt.open("x", encoding="utf8") as stream:
        json.dump(receipt, stream, indent=2)
        stream.write("\n")
    print("Verified", [(case["iterations"], case["max_abs_error"]) for case in cases])


if __name__ == "__main__":
    main()
