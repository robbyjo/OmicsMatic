"""Compare packaged CLI outputs to upstream Python on deterministic prepared coordinates."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))

def save(path, data):
    with path.open("w", encoding="utf-8", newline="") as f:
        csv.writer(f, delimiter="\t", lineterminator="\n").writerows(data)

def reference(work):
    import numpy as np
    from pynndescent import NNDescent
    import scanorama
    import random

    def coords(name, offset):
        return np.array([r[offset:] for r in rows(work / name)[1:]], dtype=float)
    ref = coords("ref.tsv", 1)
    query = coords("q.tsv", 1)
    random.seed(17)
    np.random.seed(17)
    index = NNDescent(ref, random_state=17, n_jobs=1)
    ri, rd = index.query(ref, k=100)
    qi, qd = index.query(query, k=100)
    for file, indices, distances, prefix in [
            ("reference.tsv", ri, rd, "r"), ("neighbors.tsv", qi, qd, "q")]:
        data = rows(work / "query" / file)[1:]
        assert len(data) == indices.size
        for i, indices_i in enumerate(indices):
            for j, neighbor in enumerate(indices_i):
                row = data[i * 100 + j]
                assert row[:3] == [f"{prefix}{i}", str(j+1), f"r{neighbor}"]
                assert np.float32(row[3]) == np.float32(distances[i, j])
                if prefix == "q":
                    u, v = set(indices_i), set(ri[neighbor])
                    assert int(row[4]) == len(u & v)
                    assert abs(float(row[5]) - (len(u & v) / len(u | v))**2) < 1e-14
    batch = coords("pcs.tsv", 2)
    random.seed(17)
    np.random.seed(17)
    expected = np.concatenate(scanorama.assemble(
        [batch[:48].copy(), batch[48:].copy()], ds_names=["0", "1"],
        knn=20, sigma=15, approx=True, alpha=0.10))
    integrated = rows(work / "integrate" / "integrated.tsv")
    assert [r[:2] for r in integrated] == [r[:2] for r in rows(work / "pcs.tsv")]
    assert integrated[0] == rows(work / "pcs.tsv")[0]
    actual = np.array([r[2:] for r in integrated[1:]], dtype=float)
    assert np.max(np.abs(expected - batch)) > 1e-4
    np.testing.assert_allclose(actual, expected, rtol=1e-8, atol=1e-10)

def main():
    import random
    from concurrent.futures import ThreadPoolExecutor
    parser = argparse.ArgumentParser()
    for key in ("java", "jar", "python", "work", "receipt"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    work = args.work.resolve()
    jar = args.jar.resolve(strict=True)
    java = args.java.resolve(strict=True)
    python = args.python.resolve(strict=True)
    work.mkdir(parents=True, exist_ok=False)
    script = Path(__file__).resolve()
    for key in ("NUMBA_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ.setdefault("NUMBA_CACHE_DIR", str(work / "cache"))
    os.environ.setdefault("MPLCONFIGDIR", str(work / "mpl"))

    def check(name, rc, op, *params, exe=python):
        root = work / name
        command = [java, "-jar", jar, "atlas-neighbors", op, *params, "--seed", "17",
                   "--python", exe, "--out", root, "--no-config", "--no-log"]
        r = subprocess.run(command, cwd=work, capture_output=True, timeout=900)
        if r.returncode != rc:
            raise AssertionError((name, r.returncode, r.stdout[-1200:], r.stderr[-1200:]))
        status = json.loads((root / "analysis-status.json").read_text())
        assert status["exit_code"] == rc
        if rc:
            assert not list(root.glob("*.tsv"))
            warning = "FAIL2" if rc == 2 else "SKIP3"
            assert warning in (root / "WARNINGS.md").read_text() and warning.encode() in r.stderr
        else:
            assert status["status"] == "completed"

    rng = random.Random(128)
    axes = [f"PC{i}" for i in range(6)]
    ref = [[rng.gauss(i % 3, 0.6) for _ in axes] for i in range(145)]
    save(work / "ref.tsv", [["cell", *axes]] + [[f"r{i}", *r] for i,r in enumerate(ref)])
    save(work / "q.tsv", [["cell", *axes]] +
         [[f"q{i}", *(v + 0.05 for v in r)] for i,r in enumerate(ref[:13])])
    save(work / "pcs.tsv", [["cell", "batch", *axes]] +
         [[f"c{i}", "Z" if i < 48 else "A", *(v + 0.22*(i//48) for v in ref[i % 48])]
          for i in range(96)])
    pcs = ("integrate", "--input", work / "pcs.tsv")
    check("bad-k", 2, *pcs, "--k", "49")
    check("absent", 3, *pcs, exe=work / "no-atlas-python.exe")
    with ThreadPoolExecutor(max_workers=2) as pool:
        job = pool.submit(check, "query", 0, "query", "--reference", work / "ref.tsv",
                          "--query", work / "q.tsv")
        check("integrate", 0, *pcs)
        job.result()
    subprocess.run([python, "-I", "-B", script, "reference", work], check=True, cwd=work, timeout=900)
    receipt = {"jar_sha256":sha(jar), "verifier_sha256":sha(script), "exit_codes":[0,2,3],
               "fixture":"synthetic prepared coordinates", "reference_edges":14500,
               "query_edges":1300, "integrated_coordinates":576,
               "providers":[(work / name / "versions.txt").read_text().strip()
                            for name in ("query", "integrate")],
               "result_sha256":{p.name:sha(p) for p in sorted(work.glob("*/*.tsv"))}}
    with args.receipt.open("x", encoding="utf-8") as f:
        json.dump(receipt, f, sort_keys=True, indent=2)
        f.write("\n")
    print("PASS", json.dumps(receipt, sort_keys=True))

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use an interpreter with assertions enabled.")
    if len(sys.argv) == 3 and sys.argv[1] == "reference":
        reference(Path(sys.argv[2]))
    else:
        main()
