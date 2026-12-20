#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare protein-groups audit results with five independent public MaxQuant exports."""
import argparse
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import runpy
import subprocess
from tempfile import TemporaryDirectory
import zlib

HERE = Path(__file__).resolve().parent
PINS = HERE.parent / "ibaq" / "charge.json"
NAME = "proteinGroups.txt"
# Source rows, samples and decimal discrepancies between group totals and sample sums.
EXPECTED = {"PXD047765": (1796, 6, 1541), "PXD058540": (593, 2, 218),
            "PXD053008": (1036, 8, 695), "PXD087375": (479, 2, 157),
            "PXD077204": (1591, 18, 1307)}
FLAGS = ("Reverse", "Potential contaminant", "Only identified by site")
GROUPS = ("ROW PROTEIN_IDS GENE_NAMES PROTEIN_NAMES MEMBERS CON_IDS REV_IDS REVERSE CONTAMINANT "
          "SITE_ONLY MSMS REPORTED SUM DELTA STATUS").split()
MEASUREMENTS = ("ROW SAMPLE PEPTIDES COVERAGE_PCT INTENSITY PEPTIDE_POSITIVE COVERAGE_POSITIVE "
                "INTENSITY_POSITIVE").split()
SAMPLES = ("SAMPLE GROUPS PEPTIDE_POSITIVE COVERAGE_POSITIVE INTENSITY_POSITIVE "
           "PEPTIDE_WITH_ZERO_INTENSITY INTENSITY_WITH_ZERO_PEPTIDES PEPTIDE_COVERAGE_MISMATCH "
           "MISSING_PEPTIDES MISSING_COVERAGE MISSING_INTENSITY INTENSITY_SUM").split()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inputs(source, fetch):
    pins = json.loads(PINS.read_bytes())
    if fetch:
        restore = runpy.run_path(str(HERE.parent / "mqdesign" / "compare.py"))["restore"]
    result = {}
    for accession in EXPECTED:
        pin = pins[accession]["files"][NAME]
        path = source / accession / NAME
        if fetch and not path.exists():
            block = restore(NAME, pin)
            if "crc32" in pin:
                require(f"{zlib.crc32(block):08x}" == pin["crc32"], f"{accession} member CRC mismatch")
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as stream:
                stream.write(block)
        require(path.is_file() and path.stat().st_size == pin["bytes"] and sha(path) == pin["sha256"],
                f"Restore the original {accession}/{NAME} under --source and retry")
        result[accession] = (path, pin)
    return result


def fields(line):
    # MaxQuant uses literal tab separators. Preserve whitespace, quotes and terminal empties.
    return line.rstrip("\r\n").split("\t")


def compare(folder, file, header, expected):
    """Check every row and column in order, including the last row and all empty fields."""
    with (folder / file).open(encoding="utf-8") as stream:
        require(fields(next(stream, "")) == header, f"Unexpected header in {file}")
        n = 0
        for n, row in enumerate(expected, 1):
            actual = fields(next(stream, ""))
            require(len(actual) == len(header) == len(row), f"Missing or malformed {file} line {n+1}")
            for key, got, want in zip(header, actual, row):
                if isinstance(want, Decimal):
                    equal = Decimal(got) == want
                else:
                    equal = got == str(want)
                require(equal, f"{file} line {n+1} {key}. Expected {want!r}, found {got!r}")
        require(not stream.readline(), f"Extra rows in {file}")
        return n * len(header)


def reference(path):
    with path.open(encoding="utf-8-sig") as source:
        columns = fields(next(source))
        require(len(columns) == len(set(columns)), "Duplicate control column")
        data = [dict(zip(columns, fields(line), strict=True)) for line in source]
    samples = [c.removeprefix("Peptides ") for c in columns if c.startswith("Peptides ")]
    require(samples and data, "Missing samples or protein groups")
    keys = [[f"Peptides {s}", f"Sequence coverage {s} [%]", f"Intensity {s}"] for s in samples]
    groups, observations, sample_rows = [], [], []
    discrepancies = []
    # These five pinned exports have complete numeric fields. Missing data here means drift.
    for line, record in enumerate(data, 2):
        ids = record["Protein IDs"].split(";")
        raw = record["Intensity"]
        total = sum(Decimal(record[i]) for p, c, i in keys)
        delta = Decimal(raw) - total
        if delta:
            discrepancies.append((line, delta))
        groups.append([line, record["Protein IDs"], record.get("Gene names", "NA"),
                       record.get("Protein names", "NA"), len(ids),
                       sum(t.startswith("CON__") for t in ids), sum(t.startswith("REV__") for t in ids),
                       *(record.get(k, "NA") for k in FLAGS), record["MS/MS count"],
                       raw, total, delta, "DIFFERENT" if delta else "MATCH"])
        for sample, names in zip(samples, keys):
            values = [record[k] for k in names]
            observations.append([line, sample, *values, *(int(Decimal(x) > 0) for x in values)])

    # Recompute sample totals down each column independently of the group comparisons.
    for sample, (p, c, i) in zip(samples, keys):
        positive = [{j for j, r in enumerate(data) if Decimal(r[key]) > 0} for key in (p, c, i)]
        peptides, coverage, intensity = positive
        sample_rows.append([sample, len(data), *map(len, positive),
                            len(peptides - intensity), len(intensity - peptides), len(peptides ^ coverage),
                            0, 0, 0, sum(Decimal(r[i]) for r in data)])

    matrices = {}
    for j, tag in enumerate(("peptides", "coverage", "intensity")):
        matrix = [[line, r["Protein IDs"], *(r[k[j]] for k in keys)] for line, r in enumerate(data, 2)]
        matrices[tag + ".tsv"] = (["ROW", "PROTEIN_IDS", *samples], matrix)
    tables = {"groups.tsv": (GROUPS, groups), "measurements.tsv": (MEASUREMENTS, observations),
              "samples.tsv": (SAMPLES, sample_rows), **matrices}
    summary = dict(groups=len(groups), measurements=len(observations), samples=samples,
                   sample_totals={r[0]: str(r[-1]) for r in sample_rows},
                   multi_id_groups=sum(g[4] > 1 for g in groups),
                   con_ids=sum(g[5] for g in groups), rev_ids=sum(g[6] for g in groups),
                   flags={k: sum(r.get(k) == "+" for r in data) for k in FLAGS},
                   msms=sum(int(r["MS/MS count"]) for r in data),
                   different_totals=len(discrepancies),
                   largest_abs_delta=str(max((abs(d) for _, d in discrepancies), default=0)),
                   first_differences=[dict(line=n, delta=str(d)) for n, d in discrepancies[:5]],
                   peptide_with_zero_intensity=sum(r[5] for r in sample_rows),
                   intensity_with_zero_peptides=sum(r[6] for r in sample_rows),
                   peptide_coverage_mismatch=sum(r[7] for r in sample_rows))
    return tables, summary


def verify(args, accession, path, pin):
    expected, summary = reference(path)
    require((summary["groups"], len(summary["samples"]), summary["different_totals"]) == EXPECTED[accession],
            f"{accession} independent control totals changed")
    with TemporaryDirectory(prefix="protein-groups-") as tmp:
        dest = Path(tmp) / "audit"
        command = [args.java, "-jar", args.jar, "protein-groups", "audit", "--format", "tsv",
                   "--input", path, "--out", dest, "--no-config", "--no-log"]
        proc = subprocess.run(command, cwd=tmp, timeout=180, capture_output=True, encoding="utf-8",
                              errors="replace")
        require(proc.returncode == 0,
                f"{accession} exited {proc.returncode}. {(proc.stdout + proc.stderr)[-750:]}")
        status = json.loads((dest / "analysis-status.json").read_bytes())
        require(status["exit_code"] == 0 and status["status"] == "completed-with-warnings"
                and (dest / "WARNINGS.md").stat().st_size > 0, f"{accession} missing discrepancy warning")
        checked = {name: compare(dest, name, *table) for name, table in expected.items()}
    require(sha(path) == pin["sha256"], f"{accession} changed during comparison")
    return dict(**summary, fields_checked=sum(checked.values()), fields_by_table=checked,
                input_sha256=pin["sha256"], input_bytes=pin["bytes"], url=pin["url"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "source", "report"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--fetch", action="store_true", help="Download missing pinned proteinGroups files only")
    args = parser.parse_args()
    require(not args.report.exists() and not args.report.is_symlink(), "Use a new --report file")
    args.jar = args.jar.resolve(strict=True)
    args.java = args.java.resolve(strict=True)
    jar_hash = sha(args.jar)
    files = inputs(args.source.resolve(), args.fetch)
    datasets = {}
    for accession, (path, pin) in files.items():
        datasets[accession] = verify(args, accession, path, pin)
    require(jar_hash == sha(args.jar), "JAR changed during comparison")
    totals = {key: sum(d[key] for d in datasets.values()) for key in
              ("groups", "measurements", "fields_checked", "different_totals",
               "peptide_with_zero_intensity", "intensity_with_zero_peptides", "peptide_coverage_mismatch")}
    report = dict(status="PASS", jar_sha256=jar_hash, pins_sha256=sha(PINS),
                  scope="Public measurement exports only. Licensed searches skipped.",
                  datasets=datasets, totals=totals)
    with args.report.open("x", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=2, sort_keys=True)
        stream.write("\n")
    print(f"PASS. All {totals['fields_checked']} fields match the five reference exports.")
    print(f"WARNING. Retain the {totals['different_totals']} differences between reported intensities "
          "and sums of sample values. Licensed searches remain skipped.")


if __name__ == "__main__":
    main()
