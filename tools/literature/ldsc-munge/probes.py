#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare Java ldsc-tools munge with unmodified CBIIT LDSC on synthetic tables.

Run with the Python environment containing the pinned upstream dependencies:
    python probes.py JAVA JAR MUNGE_SCRIPT NEWDIR

The driver itself uses only the standard library. It reads no study data.
Compressed summary input hits a Python 3 bytes/text bug in the upstream
read_header(). Check that failure and use identical uncompressed bytes for
the upstream numerical comparison. Compressed merge tables work directly.
"""

import argparse
import csv
from dataclasses import dataclass
import gzip
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory


COMMIT = "6c673952cee74bd5c57aef1555a03b1c015399a0"
PINS = {
    "munge_sumstats.py": "65783b746c36ea13a4c1bb64fe210acec9c9cf910a5706081aee3a76ad102be6",
    "ldscore/sumstats.py": "56d1fc8b76b26ff0f93257610c5c2f20298f261747ae6d1ca07e139b0fd4936e",
    "ldsc.py": "4236e817b1c7443131a9f078390072c38bee85112e891c29351e3e7d663b8a25",
}
FIELDS = {"SNP", "A1", "A2", "N", "Z"}
TOLERANCE = 1e-10


@dataclass(frozen=True)
class Probe:
    name: str
    table: str
    order: tuple[str, ...] = ()
    flags: tuple[str, ...] = ()
    panel: str = ""
    missing: tuple[str, ...] = ()
    compressed: bool = False
    error: str = ""


# No N threshold specified. Deduplicate after quality checks but before the
# sample size filter. The first rs13 fails quality, the first rs14 fails N.
QUALITY = Probe("beta_filters", """\
SNP A1 A2 P BETA N INFO FRQ
rs1 a C 0.05 -0.03 10000 0.90 0.02
rs2 g t 1e-300 0.04 10000 0.99 0.95
rs3 T c 1 0.02 10000 0.95 0.3
rs4 T A 0.02 0.02 10000 0.95 0.2
rs5 G C 0.02 0.02 10000 0.95 0.2
rs6 C C 0.02 0.02 10000 0.95 0.2
rs7 A AG 0.02 0.02 10000 0.95 0.2
rs8 A C 0 0.02 10000 0.95 0.2
rs9 A C -0.01 0.02 10000 0.95 0.2
rs10 A C 1.001 0.02 10000 0.95 0.2
rs11 A C 0.02 0.02 10000 0.95 0.01
rs12 A C 0.02 0.02 10000 0.95 0.995
rs13 A C 0.02 0.02 10000 0.89 0.2
rs13 C A 0.03 -0.02 10000 0.91 0.2
rs14 A C 0.02 0.02 10 0.95 0.2
rs14 C A 0.03 -0.02 10000 0.95 0.2
rs15 G A 0.03 0.00 10000 1.05 0.2
rs15 A G 0.05 -0.02 10000 0.95 0.2
rs16 G A 0.12 0.02 10000 NA 0.2
rs17 G A 0.12 0.02 10000 0.95 .
rs18 G A 0.12 NA 10000 0.95 0.2
rs19 G A 0.12 0.02 10000 0.95 1.1
""", ("rs1", "rs2", "rs3", "rs13", "rs15"))

# Interpolated 90th percentile is 97, so 64 < 97/1.5 < 65.
QUANTILE = Probe("default_n_quantile", """\
SNP A1 A2 P BETA N INFO FRQ
rs20 C A 0.02 0.03 64 0.99 0.2
rs21 C A 0.02 0.03 65 0.99 0.2
rs22 C A 0.08 -0.03 90 0.99 0.2
rs23 C A 0.42 0.01 100 0.99 0.2
""", ("rs21", "rs22", "rs23"))

# --signed-sumstats overrides the deliberately contradictory BETA signs.
CUSTOM = Probe("custom_signed", """\
SNP A1 A2 P BETA N INFO FRQ DELTA
rs30 A G 0.01 0.05 10 0.90 0.011 -0.03
rs31 A G 0.001 -0.05 11 0.95 0.02 0.01
rs32 A G 0.1 0.05 9 0.9 0.02 -0.01
rs33 A G 0.1 -0.05 12 0.899 0.02 0.02
rs34 A G 0.1 0.05 12 0.9 0.01 -0.01
""", ("rs30", "rs31"), flags=("--signed-sumstats", "DELTA,0", "--n-min", "10",
                                "--info-min", "0.9", "--maf-min", "0.01"))

ODDS = Probe("constant_n_or_gzip", """\
SNP A1 A2 P OR INFO FRQ
rs40 A C 0.05 0.96 1 0.2
rs41 A C 0.01 1 1 0.2
rs42 A C 1e-20 1.03 1 0.2
""", ("rs40", "rs41", "rs42"), flags=("--N", "10000"), compressed=True)

# Among the two largest total sample sizes the mean case fraction is 0.4.
# The resulting effective Ns are 50, 150, 47.5 and 2.5 (last excluded).
CASE_CONTROL = Probe("case_control_n", """\
SNP A1 A2 P BETA N_CAS N_CON INFO FRQ
rs50 C T 0.01 -0.03 20 80 1 0.2
rs51 C T 0.02 0.03 60 40 1 0.2
rs52 C T 0.03 0.01 19 41 1 0.2
rs53 C T 0.04 0.02 1 19 1 0.2
""", ("rs50", "rs51", "rs52"), flags=("--n-min", "10"))

# Identity, swap, complement and swapped complement retain the summary
# alleles and effect signs. A mismatch, absent ID and filtered variant leave
# blank fields in panel order. rs68 is absent from the panel.
MERGE = Probe("allele_merge", """\
SNP A1 A2 P BETA N INFO FRQ
rs61 A C 0.01 -0.03 1000 0.99 0.2
rs62 c A 0.02 0.03 1000 0.99 0.2
rs63 T G 0.03 -0.02 1000 0.99 0.2
rs64 G t 0.04 0.02 1000 0.99 0.2
rs65 A G 0.05 -0.03 1000 0.99 0.2
rs67 T A 0.06 0.03 1000 0.99 0.2
rs68 G A 0.07 0.03 1000 0.99 0.2
""", ("rs64", "rs66", "rs65", "rs62", "rs61", "rs67", "rs63"),
    missing=("rs66", "rs65", "rs67"), panel="""\
SNP A1 A2
rs64 A C
rs66 A C
rs65 A C
rs62 a c
rs61 A C
rs67 A C
rs63 A C
""")

FAILURES = (
    Probe("missing_n", "SNP A1 A2 P BETA\nrs1 A C 0.05 -0.02\n",
          error="Could not determine N"),
    Probe("ambiguous_signed", "SNP A1 A2 P BETA OR N\nrs1 A C 0.05 -0.02 1.02 200\n",
          error="Too many signed sumstat columns"),
    Probe("bad_median", "SNP A1 A2 P BETA N\nrs1 A C 0.05 0.5 200\n",
          error="median value of BETA"),
    Probe("no_matching_alleles", "SNP A1 A2 P BETA N\nrs1 A C 0.05 0.01 200\n",
          panel="SNP A1 A2\nrs1 A G\n", error="All SNPs have alleles that do not match"),
)
PROBES = (QUALITY, QUANTILE, CUSTOM, ODDS, CASE_CONTROL, MERGE, *FAILURES)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def tsv(text):
    return "".join("\t".join(line.split()) + "\n" for line in text.splitlines()).encode("ascii")


def execute(args, cwd, code=0, messages=()):
    proc = subprocess.run([str(arg) for arg in args], cwd=cwd, stdin=subprocess.DEVNULL,
                          stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=180)
    text = proc.stdout.decode("utf-8", "replace")
    if proc.returncode != code or not all(message in text for message in messages):
        raise RuntimeError(f"{cwd.name}: expected exit {code} and {messages}, "
                           f"received {proc.returncode}\n{text[-2400:]}")


def read(path):
    """Parse names rather than relying on source-dependent column order."""
    result = []
    with gzip.open(path, "rt", encoding="utf-8", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        header = reader.fieldnames or []
        require(len(header) == len(FIELDS) and set(header) == FIELDS,
                f"{path.name}: unexpected header {header}")
        for row in reader:
            require(None not in row and None not in row.values() and row["SNP"],
                    f"{path.name}: malformed row {reader.line_num}")
            missing = [row[k] in ("", "NA") for k in ("A1", "A2", "N", "Z")]
            require(all(missing) or not any(missing), f"{path.name}: partial NA at {row['SNP']}")
            if all(missing):
                result.append((row["SNP"], None))
            else:
                n, z = float(row["N"]), float(row["Z"])
                require(math.isfinite(n) and math.isfinite(z), f"Nonfinite value at {row['SNP']}")
                result.append((row["SNP"], (row["A1"], row["A2"], n, z)))
    return result


def compare(path, expected):
    observed = read(path)
    require(len(observed) == len(expected),
            f"{path.name}: expected {len(expected)} rows, found {len(observed)}")
    largest = 0.0
    for i, ((snp, ref), (name, got)) in enumerate(zip(expected, observed), 1):
        require(snp == name, f"{path.name} row {i}: expected {snp}, found {name}")
        where = f"{path.name} {snp}: reference {ref}, Java {got}"
        if ref is None or got is None:
            require(ref is got, where)
            continue
        require(ref[:3] == got[:3], where)
        error = abs(ref[3] - got[3])
        require(error <= TOLERANCE, where)
        largest = max(largest, error)
    return largest


def check(probe, work, script, java, jar):
    upstream, native = work / "reference", work / "java"
    upstream.mkdir(parents=True)
    native.mkdir()
    table = tsv(probe.table)
    source = [sys.executable, "-B", script, "--out", "munge"]
    target = [java, "-jar", jar, "ldsc-tools", "munge", "--out", "result"]
    opts = list(probe.flags)
    if probe.panel:
        panel = gzip.compress(tsv(probe.panel), mtime=0)
        for directory in (upstream, native):
            (directory / "panel.tsv.gz").write_bytes(panel)
        opts.extend(("--merge-alleles", "panel.tsv.gz"))

    metrics = dict(input_rows=len(probe.table.splitlines()) - 1, options=opts)
    filename = "input.tsv"
    if probe.compressed:
        compressed = gzip.compress(table, mtime=0)
        failed = work / "reference-gzip"
        failed.mkdir()
        filename += ".gz"
        (failed / filename).write_bytes(compressed)
        execute([*source, "--sumstats", filename, *opts], failed, 1,
                ("read_header", "TypeError", "bytes-like object"))
        require(not (failed / "munge.sumstats.gz").exists(), "Unexpected compressed reference output")
        (native / filename).write_bytes(compressed)
        table = gzip.decompress(compressed)
        metrics["gzip_reference"] = "Expected Python 3 header TypeError. Compared decompressed input."
    else:
        (native / filename).write_bytes(table)
    (upstream / "input.tsv").write_bytes(table)
    execute([*source, "--sumstats", "input.tsv", *opts], upstream, 1 if probe.error else 0,
            (probe.error,) if probe.error else ())
    execute([*target, "--sumstats", filename, *opts], native, 2 if probe.error else 0)
    reference = upstream / "munge.sumstats.gz"
    primary = native / "result/munge.sumstats.gz"
    complete = native / "result/complete.sumstats.gz"
    if probe.error:
        require(not any(p.exists() for p in (reference, primary, complete)),
                "Unexpected sumstats output for a rejected input")
        return dict(metrics, expected_error=probe.error, reference_exit=1, java_exit=2)

    ref = read(reference)
    require(tuple(s for s, _ in ref) == probe.order, f"Unexpected upstream row order: {ref}")
    require(tuple(s for s, r in ref if r is None) == probe.missing,
            f"Unexpected upstream NA rows: {ref}")
    retained = [(s, r) for s, r in ref if r is not None]
    return dict(metrics, rows=len(ref), complete_rows=len(retained), missing=len(probe.missing),
                max_abs_z_error=compare(primary, ref),
                complete_max_abs_z_error=compare(complete, retained))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("java", "jar", "munge_script", "newdir"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    java, jar, script = (p.resolve(strict=True) for p in (args.java, args.jar, args.munge_script))
    require(script.name == "munge_sumstats.py", "Expected munge_sumstats.py")
    for name, expected in PINS.items():
        require(sha(script.parent / name) == expected, f"Unexpected CBIIT source SHA-256 for {name}")
    versions = {name: importlib.metadata.version(name) for name in ("numpy", "pandas", "scipy")}
    out = args.newdir.resolve()
    out.mkdir(parents=True, exist_ok=False)
    cases = {}
    for probe in PROBES:
        try:
            with TemporaryDirectory(prefix=probe.name + "-", dir=out) as tmp:
                cases[probe.name] = check(probe, Path(tmp), script, java, jar)
        except Exception as exc:
            raise RuntimeError(f"Probe {probe.name} failed: {exc}") from exc

    report = dict(status="PASS", verifier_sha256=sha(Path(__file__)), jar_sha256=sha(jar),
                  upstream_commit=COMMIT, source_sha256=PINS, python=platform.python_version(),
                  packages=versions, scope="Synthetic summary tables only", probes=cases,
                  z_abs_tolerance=TOLERANCE, expected_rejections=len(FAILURES),
                  tables_compared=len(PROBES) - len(FAILURES),
                  rows_compared=sum(c.get("rows", 0) for c in cases.values()),
                  complete_rows_compared=sum(c.get("complete_rows", 0) for c in cases.values()))
    with (out / "summary.json").open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(report, handle, indent=2, sort_keys=True, allow_nan=False)
        handle.write("\n")


if __name__ == "__main__":
    main()
