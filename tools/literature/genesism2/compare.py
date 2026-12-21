# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare four GENESIS 1.0 runs to Java M2 on the same R051 height inputs."""
import argparse
import csv
from hashlib import sha256
from io import StringIO
import json
import math
from pathlib import Path
import re
import sys


RUNS = ("female-X", "male-X", "female-autosome", "male-autosome")
SCALARS = ("pi", "pi_se", "sigma2", "sigma2_se", "a", "a_se", "h2", "h2_se",
           "n_causal", "n_causal_se", "llk", "ds", "bic")
FIELDS = ("M", "K", *SCALARS, "c0")
EXTRA = ("converged", "iterations", "aic")
MATRICES = ("information", "J", "covariance")
COLUMNS = ("pi", "sigma2", "a")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def table(path, header, count):
    raw = path.read_bytes()
    reader = csv.reader(StringIO(raw.decode("utf8")), delimiter="\t", quoting=csv.QUOTE_NONE)
    check(next(reader, []) == list(header), f"Unexpected header in {path}")
    rows = list(reader)
    check(len(rows) == count and all(len(row) == len(header) for row in rows), f"Check dimensions in {path}")
    return rows, sha256(raw).hexdigest()


def finite(value, name):
    number = float(value)
    check(math.isfinite(number), f"Nonfinite {name}")
    return number


def integer(value, name):
    check(re.fullmatch("[1-9][0-9]*", value), f"Expected a positive integer for {name}")
    return int(value)


def read_run(folder, java):
    header = (*FIELDS, *EXTRA) if java else FIELDS
    records, estimates_digest = table(folder / "estimates.tsv", header, 1)
    row = dict(zip(header, records[0], strict=True))
    exact = {k: integer(row[k], f"{folder}/{k}") for k in ("M", "K", "c0")}
    check(exact["M"] == (38231 if folder.name.endswith("-X") else 1070777), f"Unexpected M in {folder}")
    values = {k: finite(row[k], f"{folder}/{k}") for k in SCALARS}
    if java:
        check(row["converged"] in ("true", "false"), f"Check convergence flag in {folder}")
        exact["converged"] = row["converged"] == "true"
        exact["iterations"] = integer(row["iterations"], f"{folder}/iterations")
        values["aic"] = finite(row["aic"], f"{folder}/aic")
    else:
        # The oracle exports llk and the effective degrees of freedom but not AIC.
        values["aic"] = finite(-2*values["llk"] + 2*values["ds"], f"{folder}/derived AIC")
    matrix, matrix_digest = table(folder / "matrices.tsv", ("matrix", "row", *COLUMNS), 9)
    cells = {}
    for i, fields in enumerate(matrix):
        key, index = MATRICES[i//3], str(i % 3 + 1)
        check(fields[:2] == [key, index], f"Expected {key} row {index} in {folder}/matrices.tsv")
        for column, raw in zip(COLUMNS, fields[2:], strict=True):
            name = f"{key}[{index},{column}]"
            cells[name] = finite(raw, f"{folder}/{name}")
    return exact, values, cells, {"estimates.tsv": estimates_digest, "matrices.tsv": matrix_digest}


def check_snps(ref, test, expected):
    """Compare before counting distinct IDs. Preserve all repeats in the sequence hash."""
    digest = sha256()
    unique = set()
    count = 0
    with (ref / "snps.txt").open(encoding="utf8") as r, (test / "snps.txt").open(encoding="utf8") as j:
        for count, (left, right) in enumerate(zip(r, j, strict=True), 1):
            snp = left.removesuffix("\n")
            check(snp and not any(c.isspace() for c in snp), f"Invalid SNP at {ref.name} row {count}")
            check(snp == right.removesuffix("\n"), f"SNP order or ID differs at {ref.name} row {count}")
            digest.update((snp + "\n").encode("utf8"))
            unique.add(snp)
    check(count == expected, f"{ref.name} had {count} SNPs, expected K={expected}")
    return dict(count=count, distinct=len(unique), repeated_rows=count-len(unique),
                sequence_sha256_lf=digest.hexdigest())


def errors(reference, actual, tolerance):
    cells = {}
    for key, a in reference.items():
        b = actual[key]
        delta = finite(abs(a-b), f"absolute error for {key}")
        # No absolute tolerance floor. Zero versus nonzero gives 1, sign flips at least 1.
        relative = delta/max(abs(a), abs(b)) if delta else 0.
        cells[key] = dict(oracle=a, java=b, absolute_error=delta, relative_error=relative,
                           within_tolerance=relative <= tolerance)
    worst = max(cells, key=lambda k: cells[k]["relative_error"])
    return dict(count=len(cells), worst_field=worst, max_relative_error=cells[worst]["relative_error"],
                max_absolute_error=max(c["absolute_error"] for c in cells.values()), fields=cells)


def compare(oracle, java, rtol=1e-6):
    check(0 <= rtol < 1, "Use a finite --rtol in [0,1)")
    check(oracle.resolve() != java.resolve(), "Supply separate oracle and Java results")
    for root in (oracle, java):
        check({p.name for p in root.iterdir() if p.is_dir()} == set(RUNS),
              f"Expected exactly these run directories under {root}: {', '.join(RUNS)}")
    runs, failures, warnings = {}, [], []
    for name in RUNS:
        r, j = oracle/name, java/name
        exact, values, cells, source = read_run(r, False)
        meta, measured, observed, candidate = read_run(j, True)
        for key in exact:
            check(exact[key] == meta[key], f"{name} {key} mismatch, R={exact[key]}, Java={meta[key]}")
        snps = check_snps(r, j, exact["K"])
        result = dict(**meta, snps=snps, oracle_sha256=source, java_sha256=candidate,
                      estimates=errors(values, measured, rtol), matrices=errors(cells, observed, rtol))
        for group in ("estimates", "matrices"):
            for key, cell in result[group]["fields"].items():
                if not cell["within_tolerance"]:
                    failures.append(f"{name}/{key}")
        if not meta["converged"]:
            warnings.append(f"{name} did not converge in Java. Do not interpret the estimates or model criteria.")
        runs[name] = result
    return dict(status="FAIL" if failures else "PASS", rtol=rtol,
                scope="Same-input numerical comparison only. Published estimates are checked separately.",
                error_rule="Absolute difference divided by the larger absolute magnitude, zero for two zeros.",
                aic_reference="Derived from R as -2*llk + 2*ds.",
                runs=runs, snp_rows=sum(v["K"] for v in runs.values()),
                estimate_count=len(runs)*len(SCALARS), derived_aic_count=len(runs),
                matrix_entry_count=sum(v["matrices"]["count"] for v in runs.values()),
                max_relative_error=max(v[group]["max_relative_error"]
                                       for v in runs.values() for group in ("estimates", "matrices")),
                failures=failures, warnings=warnings)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("oracle", "java", "out"):
        parser.add_argument("--"+key, type=Path, required=True)
    parser.add_argument("--rtol", type=float, default=1e-6)
    args = parser.parse_args()
    try:
        check(not args.out.exists(), "Use a new comparison JSON path")
        result = compare(args.oracle, args.java, args.rtol)
        with args.out.open("x", encoding="utf8") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
        for warning in result["warnings"]:
            print("WARNING. " + warning, file=sys.stderr)
        if result["failures"]:
            raise ValueError(f"Out-of-tolerance fields in {args.out}, starting with {result['failures'][0]}")
        print(f"Checked {result['snp_rows']} ordered SNP rows across four runs. "
              f"Maximum relative error {result['max_relative_error']:.6g}.")
    except (OSError, ValueError, csv.Error) as exc:
        parser.exit(2, f"FAIL2. {exc}\nCheck the two result sets, SNP order, M2 settings and input versions.\n")


if __name__ == "__main__":
    main()
