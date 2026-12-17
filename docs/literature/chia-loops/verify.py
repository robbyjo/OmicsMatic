# SPDX-License-Identifier: GPL-3.0-or-later
"""ChiaSig demo replay and a separate independent fitted-margin probability check."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
from hashlib import sha256
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import scipy
from scipy.stats import nchypergeom_fisher

UPSTREAM = "https://github.com/cheehongsg/ChiaSigScaled/tree/d1ff6164940e26c49affe0a78fcec2527db45da4"
DEMO = "demo_K562Pol2.bedpe.gz"
PINS = {
    "Paulsen-Package_ChiaSigCPPv093.zip": "5f2eafb3f68502b2301ad1c7388b2bb5d7ae4a809994462986267d04319fe19c",
    DEMO: "3548ccb3c561e858fa4f7ddc2e804bc6c8b5c5941717710c1aee3586d65694b9",
}
SUBSET = "c57bc7f776040095e0ebf6e59bcc53d9fda25597a574e5d0aaf731611e1e90e8"
GRID = list(product((1000000, 2000000, 4000000), (2, 3), (2, 3)))


def check(ok, detail):
    if not ok:
        raise ValueError(detail)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def verify(a, root):
    for name, expected in PINS.items():
        check(digest(a.source / name) == expected, "Check source SHA-256 of " + name)
    with gzip.open(a.source / DEMO, "rb") as f:
        selected = b"".join(row for row in f if row.partition(b"\t")[0] in (b"chr13", b"chr18", b"chr21"))
    bedpe = root / "contacts.bedpe"
    bedpe.write_bytes(selected)
    check(digest(bedpe) == SUBSET, "Demo subset differs")
    counts = {tuple(line.split()[:6]): int(line.split()[6]) for line in selected.decode().splitlines()}
    check(len(counts) == 3126, "Duplicate or missing contacts")

    def cli(name, mode, path, *flags, code=0):
        out = root / name
        cmd = [a.java, "-jar", a.jar, "chia-loops", mode, "--input", path, *flags,
               "--out", out, "--no-config", "--no-log"]
        p = subprocess.run(cmd, cwd=root, capture_output=True, timeout=600)
        check(p.returncode == code, (name, p.returncode, p.stdout[-600:], p.stderr[-600:]))
        if not code:
            check(out.is_dir(), "Missing output for " + name)
        else:
            check(not any((out / file).exists() for file in ("scores.tsv", "support.tsv", "consensus.bedpe")),
                  "Unexpected analysis results for " + name)
        return out

    def direct(triple):
        m, cap, cut = triple
        key = f"{m}-{cap}-{cut}"
        folder = root / ("reference-" + key)
        folder.mkdir()
        (folder / "contacts.bedpe").write_bytes(selected)
        cmd = [a.program, "-m", "8000", "-S", "4", "-s", "6", "-A", "0.01", "-a", "0.1",
               "-n", "1000", "-M", str(m), "-C", str(cap), "-c", str(cut), "contacts.bedpe"]
        p = subprocess.run(cmd, cwd=folder, capture_output=True, timeout=180)
        check(p.returncode == 0, (key, p.stderr[-600:]))
        return key, p.stdout.decode("ascii").splitlines()

    with ThreadPoolExecutor(max_workers=2) as workers:
        pending = [workers.submit(direct, triple) for triple in GRID]
        outputs = {grid: cli(grid, "call", bedpe, "--program", a.program, "--grid", grid)
                   for grid in ("factorial", "paired")}
        raw = dict(job.result() for job in pending)

    grids = {}
    for name, out in outputs.items():
        chosen = [f"{m}-{a}-{b}" for m, a, b in GRID if name == "factorial" or a == b]
        calls = {}
        for key in chosen:
            rows = raw[key]
            actual = (out / (key + ".bedpe")).read_text(encoding="ascii").splitlines()
            check(actual == rows, (name, key, "ChiaSig call output differs"))
            pairs = {tuple(r.split()[:6]): float(r.split()[6]) for r in rows}
            check(len(pairs) == len(rows) > 0 and pairs.keys() <= counts.keys(), (name, key, "Anchors"))
            calls[key] = pairs
        union = set.union(*(set(d) for d in calls.values()))
        shared = set.intersection(*(set(d) for d in calls.values()))
        rows = table(out / "support.tsv")
        columns = ["chr1", "start1", "end1", "chr2", "start2", "end2"]
        support = {tuple(r[col] for col in columns): r for r in rows}
        check(support.keys() == union and len(rows) == len(union), (name, "Union"))
        for pair, row in support.items():
            scores = [d[pair] for d in calls.values() if pair in d]
            check((int(row["count"]), int(row["support"]), int(row["runs"]), float(row["worst_p"]))
                  == (counts[pair], len(scores), len(calls), max(scores)), (name, pair, row))
        consensus = out / "consensus.bedpe"
        rows = consensus.read_text().splitlines()
        check(len(rows) == len(shared) > 0 and set(rows) ==
              {"\t".join((*pair, str(counts[pair]))) for pair in shared}, (name, "Intersection"))
        grids[name] = dict(runs=len(calls), union=len(union), consensus=len(shared),
                           consensus_sha256=digest(consensus),
                           per_run={k: len(v) for k, v in calls.items()})
    # Independent artificial fitted margins test the numerical tail, separate from upstream calls.
    fixtures = [
        ("zero", 0, 4, 6, 40, 1.2, 4.0, 7.1, 30),
        ("floor", 2, 10, 11, 40, 0, 8, 12, 40),
        ("tiny", 3, 12, 36, 100, 0.01, 15, 38.4, 90),
        ("degenerate", 4, 5, 6, 15, 4, 4, 7, 12),
        ("central", 5, 20, 30, 100, 3, 20, 30, 100),
        ("imbalanced", 4, 7, 43, 50, 2.315, 6.25, 36.75, 48),
        ("swapped", 4, 43, 7, 50, 2.315, 36.75, 6.25, 48),
        ("near_limit", 8, 8, 9, 15, 7.75, 8, 9, 15),
        ("moderate", 18, 130, 120, 1200, 9.542, 120, 155.25, 1230),
        ("upper", 12, 30, 34, 350, 2.0, 28.75, 31.6, 346),
    ]
    fitted = root / "fitted.tsv"
    with fitted.open("w", newline="") as f:
        writer = csv.writer(f, delimiter="\t")
        writer.writerow("id count left right total expected expected_left expected_right expected_total".split())
        writer.writerows(fixtures)
    rows = table(cli("score", "score", fitted) / "scores.tsv")
    check(len(rows) == len(fixtures), "Score count")
    differences = {}
    for (key, k, left, right, n, *expected), row in zip(fixtures, rows):
        check(key == row["id"], (key, row))
        x, l, h, t = map(np.float32, expected)
        x = max(x, np.float32(1e-20))
        den = (l - x) * (h - x)
        if float(den) <= 1e-20:
            check(row["status"] == "degenerate" and row["odds"] == "NA" and float(row["p"]) == 1, row)
            continue
        omega = float(x * (np.float32(2) * t - l - h + x) / den)
        odds = max(0.1, omega)
        check(float(row["odds"]) == odds and row["status"] == ("floor" if omega < 0.1 else "ok"), row)
        tail = float(nchypergeom_fisher.sf(k - 1, 2 * n, left, right, odds))
        observed = float(row["p"])
        check(0 < observed <= 1 and math.isclose(observed, tail, rel_tol=1e-9, abs_tol=1e-12),
              (key, observed, tail))
        differences[key] = abs(observed - tail)

    cli("no-input", "score", root / "absent.tsv", code=3)
    cli("no-program", "call", bedpe, "--program", root / "missing.exe", "--grid", "paired", code=3)
    malformed = root / "bad.bedpe"
    malformed.write_text("chr13\t200\t100\tchr13\t80000\t80100\t4\n")
    cli("invalid", "call", malformed, "--program", a.program, "--grid", "paired", code=2)
    return dict(upstream=UPSTREAM, source_sha256=PINS, subset_sha256=SUBSET, contacts=len(counts),
                jar_sha256=digest(a.jar), program_sha256=digest(a.program), grids=grids,
                scores=dict(rows=len(fixtures), scipy_tails=len(differences),
                            max_abs_error=max(differences.values()), degenerate=1),
                scipy=scipy.__version__, numpy=np.__version__,
                diagnostics={"missing_input": 3, "missing_program": 3, "invalid_contact": 2})

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "program", "java", "jar", "out"):
        parser.add_argument("--" + key, required=True, type=lambda x: Path(x).absolute())
    args = parser.parse_args()
    check(not args.out.exists(), "Specify a new output")
    with tempfile.TemporaryDirectory(dir=args.out.parent, prefix="chia-check-") as work:
        result = verify(args, Path(work))
    with args.out.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")
    print(result["grids"], result["scores"])
