# SPDX-License-Identifier: GPL-3.0-or-later
"""Check unrounded genome estimates against exact sampling without replacement."""
import argparse
import csv
import itertools
import json
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

from compare import generate, read_native, require, sha


def moments(a, b):
    """Probability of sharing 0, 1 or 2 copies by state conditional on IBD."""
    n = a + b
    den = n * (n - 1) * (n - 2) * (n - 3)
    opposite = Fraction(2 * a * (a - 1) * b * (b - 1), den)
    one = Fraction(4 * a * b * ((a - 1) * (a - 2) + (b - 1) * (b - 2)), den)
    conditional = Fraction(2 * a * b, n * (n - 1))
    return opposite, one, 1 - opposite - one, conditional, 1 - conditional


def check(root, java, jar, group, opts):
    ids, chosen, _ = generate(root)
    use = [i for i, key in enumerate(ids) if "keep" not in opts or key in chosen]
    families = [line.split() for line in (root / "data.fam").read_text().splitlines()]
    refs = [i for i in use if opts.get("nonfounders") == "yes" or families[i][2:4] == ["0", "0"]]
    data = (root / "data.bed").read_bytes()
    stride = (len(ids) + 3) // 4
    require(data[:3] == bytes((108, 27, 1)), "Expected variant-major BED")
    calls = {i: [] for i in use}
    expected = []
    for start in range(3, len(data), stride):
        for i in use:
            calls[i].append((0, None, 1, 2)[(data[start + i // 4] >> (2 * (i % 4))) & 3])
        row = [calls[i][-1] for i in refs if calls[i][-1] is not None]
        a, b = sum(row), 2 * len(row) - sum(row)
        if a and b and a + b > 3:
            expected.append(moments(a, b))
    ev = [sum(col) / len(expected) for col in zip(*expected)]
    rows = read_native(java, jar, root, group, dict(opts, mode="unbounded"))
    with (root / ("java_" + group) / "expectations.tsv").open() as source:
        e, = csv.DictReader(source, delimiter="\t")
    require(int(e["INFORMATIVE"]) == len(expected), "Frequency denominator")
    emin = max(abs(float(e[k]) - float(x)) for k, x in zip(("E00", "E01", "E02", "E11", "E12"), ev))
    require(emin < 1e-12, "Model expectations")
    worst = 0.0
    for (i, j), pair in zip(itertools.combinations(use, 2), rows, strict=True):
        require(tuple(pair[k] for k in ("FID1", "IID1", "FID2", "IID2")) == ids[i] + ids[j],
                "Pair ordering")
        counts = [0, 0, 0]
        for x, y in zip(calls[i], calls[j]):
            if x is not None and y is not None:
                counts[2 - abs(x - y)] += 1
        require(counts == [int(pair["IBS" + str(k)]) for k in range(3)], "Per-pair counts")
        n = sum(counts)
        z0 = Fraction(counts[0], n) / ev[0]
        z1 = (Fraction(counts[1], n) - z0 * ev[1]) / ev[3]
        z2 = 1 - z0 - z1
        for key, val in zip(("Z0", "Z1", "Z2", "PI_HAT"), (z0, z1, z2, z2 + z1 / 2)):
            delta = abs(float(pair[key]) - float(val))
            require(delta < 1e-11, f"{group} {i} {j} {key} differs by {delta}")
            worst = max(worst, delta)
    return dict(pairs=len(rows), frequency_samples=len(refs), loci=len(expected),
                exact_moments=[str(x) for x in ev], maximum_moment_error=emin,
                maximum_estimate_error=worst, numerical_checks=4 * len(rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("java", "jar", "report"):
        parser.add_argument("--" + option, type=Path, required=True)
    args = parser.parse_args()
    if not args.java.is_file() or not args.jar.is_file():
        print("SKIP3. Supply the path to Java and the OmicsMatic JAR.", file=sys.stderr)
        return 3
    if args.report.exists():
        parser.error("Use a new --report path")
    results = {}
    try:
        for label, options in (("founders", {}), ("all", {"nonfounders": "yes"}),
                               ("subset", {"keep": "keep.txt"})):
            with tempfile.TemporaryDirectory(prefix="genome-exact-", dir=Path.cwd()) as folder:
                results[label] = check(Path(folder), args.java.resolve(), args.jar.resolve(), label, options)
        with args.report.open("x", encoding="utf8", newline="\n") as stream:
            json.dump(dict(synthetic=True, jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                           generator_sha256=sha(Path(__file__).with_name("compare.py")), cases=results),
                      stream, allow_nan=False, indent=2)
            stream.write("\n")
    except (OSError, RuntimeError, ValueError) as exc:
        print(f"FAIL2. {exc}. Check the source, build and report location.", file=sys.stderr)
        return 2
    print("Verified", sum(v["numerical_checks"] for v in results.values()), "unrounded estimates.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
