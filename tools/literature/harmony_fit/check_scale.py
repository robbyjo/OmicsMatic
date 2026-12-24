#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Size and deterministic replay check. Simulated coordinates, no study data."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import tempfile

N, B = 230620, 35
PC = ["PC1", "PC2", "PC3", "PC4"]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def generate(folder):
    rng = random.Random(7)
    data, meta = folder / "matrix.tsv", folder / "metadata.tsv"
    with data.open("x", encoding="utf-8", newline="\n") as x, meta.open("x", encoding="utf-8", newline="\n") as m:
        x.write("\t".join(["obs_id", *PC]) + "\n")
        m.write("obs_id\tsample\n")
        for i in range(N):
            coords = [rng.random() - 0.5 for _ in PC]
            coords[i % 4] += 1.5
            coords[0] += (i % B) / 80
            x.write(f"c{i}\t" + "\t".join("%.12g" % v for v in coords) + "\n")
            j = N-1-i
            m.write(f"c{j}\tb{j % B}\n")
    return data, meta


def check(p, header, simplex=False):
    with p.open(encoding="utf-8", newline="") as stream:
        rows = csv.reader(stream, delimiter="\t")
        require(next(rows) == ["obs_id", *header], f"Wrong columns in {p.name}")
        for i in range(N):
            row = next(rows)
            require(len(row) == 5 and row[0] == f"c{i}", f"Row mismatch at {i}")
            values = list(map(float, row[1:]))
            require(all(map(math.isfinite, values)), f"Nonfinite values at {i}")
            if simplex:
                require(min(values) >= 0 and abs(sum(values)-1) <= 1e-10, f"Invalid memberships at {i}")
        require(next(rows, None) is None, "Unexpected extra cells")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("java", "jar", "report"):
        parser.add_argument("--" + k, type=Path, required=True)
    a = parser.parse_args()
    require(not a.report.exists(), "Use a new report path")
    a.jar = a.jar.resolve()
    digest = sha(a.jar)
    with tempfile.TemporaryDirectory(prefix="harmony-size-") as tmp:
        root = Path(tmp)
        data, meta = generate(root)
        dest = root / "result"
        flags = ["--batch", "sample", "--clusters", "4", "--seed", "42", "--iterations", "2"]
        subprocess.run([a.java, "-Xmx3g", "-jar", a.jar, "cell-embed", "--method", "harmony",
                        "--engine", "java", "--matrix", data, "--metadata", meta, *flags, "--out", dest,
                        "--no-config"], cwd=root, check=True, timeout=900)
        check(dest / "results.tsv", PC)
        check(dest / "memberships.tsv", [f"cluster{i+1}" for i in range(4)], True)
        with (dest / "objective.tsv").open(encoding="utf-8") as f:
            trace = list(csv.DictReader(f, delimiter="\t"))
        require(2 <= len(trace) <= 3 and all(math.isfinite(float(r["objective"])) for r in trace),
                "Unexpected objective history")
        report = dict(synthetic=True, rows=N, levels=B, components=len(PC), settings=flags,
                      inputs={p.name: sha(p) for p in [data, meta]}, objective=trace, jar_sha256=digest,
                      verifier_sha256=sha(Path(__file__)), tables={p.name: sha(p) for p in dest.glob("*.tsv")})
    require(sha(a.jar) == digest, "Changed JAR")
    with a.report.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(report, f, sort_keys=True, allow_nan=False, indent=2)
        f.write("\n")


if __name__ == "__main__":
    main()
