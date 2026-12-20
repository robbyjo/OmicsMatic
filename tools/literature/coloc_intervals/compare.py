#!/usr/bin/env python3
"""Offline P201 GWAS interval audit against the release and three hash-pinned R functions."""
import argparse
from collections import Counter
import csv
from hashlib import sha256
from io import StringIO
import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile


BASE = Path(__file__).resolve().parent
PINS = json.loads((BASE / "inputs.json").read_text(encoding="utf8"))
SUFFIX = "_coloc_res_sensitivity.tsv"


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest(path):
    with path.open("rb") as stream:
        acc = sha256()
        for block in iter(lambda: stream.read(1048576), b""):
            acc.update(block)
        return acc.hexdigest()


def verified(file, pin):
    check(file.stat().st_size == pin["bytes"] and digest(file) == pin["sha256"],
          f"Restore original bytes of {file.name} from inputs.json")
    return file


def prepare(folder, inputs):
    source = inputs / "analysis.R"
    inner = inputs / "FileS1_COLOC.zip"
    if not inner.exists():
        archive = verified(inputs / "mmc2.zip", PINS["archive"])
        with zipfile.ZipFile(archive) as book:
            data = book.read(PINS["archive"]["member"])
        inner = folder / inner.name
        inner.write_bytes(data)
    verified(source, PINS["files"][source.name])
    verified(inner, PINS["files"][inner.name])
    rows = {}
    # Read R row names independently, ignoring all author decisions when constructing oracle input.
    with (folder / "input.tsv").open("w", encoding="utf8", newline="") as output, zipfile.ZipFile(inner) as book:
        writer = csv.writer(output, delimiter="\t", lineterminator="\n")
        writer.writerow("trait gene n pp0 pp1 pp2 pp3 pp4".split())
        for member in sorted(book.namelist()):
            if not member.startswith("SupplementaryFile1_COLOC/") or not member.endswith(SUFFIX):
                continue
            trait = Path(member).name.removesuffix(SUFFIX)
            lines = csv.reader(StringIO(book.read(member).decode("utf8")), delimiter="\t")
            check(len(next(lines)) == 12, "Expected 12 R headers")
            for v in lines:
                key = (trait, v[0])
                check(len(v) == 13 and key not in rows, f"Malformed study row {key}")
                rows[key] = v
                writer.writerow([trait, v[0], v[6], *v[1:6]])
    check(len(rows) == 25701 and len({x[0] for x in rows}) == 13, "Wrong study dimensions")
    return inner, source, rows


def run(folder, args):
    proc = subprocess.run(args, cwd=folder, timeout=900, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, encoding="utf8", errors="replace")
    check(proc.returncode == 0, f"Exit {proc.returncode} from {args[0]}. {proc.stdout[-900:]}")
    return proc.stdout.strip()


def records(path):
    with path.open(encoding="utf8") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


def close(x, y, label):
    if "NA" in (x, y):
        check(x == y, f"Missingness differs for {label}")
        return 0.
    a, b = float(x), float(y)
    check(math.isclose(a, b, rel_tol=1e-12, abs_tol=0.), f"Mismatch for {label} ({a}, {b})")
    return abs(a - b)


def compare(folder, data):
    res = folder / "result"
    reference = {(r["trait"], r["gene"]): r for r in records(folder / "oracle.tsv")}
    check(reference.keys() == data.keys(), "Reference identity mismatch")
    ranges = {}
    for r in records(res / "intervals.tsv"):
        key = r["trait"], r["comparison"]
        check(key not in ranges and r["run"] == "1", f"Unexpected second interval {key}")
        ranges[key] = r
    status, admission, genes, passing, other_ids = Counter(), Counter(), Counter(), Counter(), Counter()
    seen = set()
    max_abs = Counter()
    figures = Counter()
    for row in records(res / "decisions.tsv"):
        key = row["trait"], row["comparison"]
        check(key in data and key not in seen, f"Unrecognized or repeated key {key}")
        seen.add(key)
        original = data[key]
        ref = reference[key]
        status[ref["status"]] += 1
        admission[row["admission"]] += 1
        check(row["nsnps"] == original[6], f"Variant count differs {key}")
        for col in ("call", "status", "paper_call", "n_pass", "runs", "invalid_grid"):
            check(row[col] == ref[col], f"R mismatch in {col}, {key}")
        for col in ("lower", "upper", "other_lower", "other_upper", "paper_h4"):
            max_abs[col] = max(max_abs[col], close(row[col], ref[col], (key, col)))
        check(row["reported_call"] == row["call"] == original[11], f"Published decision differs {key}")
        for name, pos in (("reported_lower", 8), ("reported_upper", 9), ("h3", 4), ("h4", 5)):
            close(row[name], original[pos], (key, name))
        if row["call"] == "PASS":
            genes[key[1]] += 1
            passing[key[0]] += 1
            check(row["admission"] == "OK", "Flagged row counted as study pass")
            if float(row["lower"]) < 1e-6:
                figures["passing_lower_below_1e_minus_6"] += 1
        if row["paper_call"] == "PASS":
            other_ids[key[1]] += 1
            figures["reweighted_pass"] += 1
        if ref["status"] != "EVALUATED":
            check(row["admission"] == "UNAVAILABLE" and row["bounds_check"] == "UNAVAILABLE"
                  and key not in ranges and original[8:10] == ["NA", "NA"], f"Unexpected interval {key}")
            continue
        expected = "SOURCE_ONLY" if ref["source_only"] == "1" else "OK"
        check(row["admission"] == expected, f"Admission differs {key}")
        check(row["bounds_check"] == "MATCH", f"Published interval disagrees {key}")
        for col, v in zip(("lower", "upper"), original[8:10]):
            close(row[col], v, (key, col))
        figures["different_at_1e_minus_6_assumed_baseline"] += row["other_check"] == "DIFFER"
        figures["with_bounds_at_1e_minus_6_assumed_baseline"] += row["other_lower"] != "NA"
        figures["negative_grid_priors"] += int(row["invalid_grid"])
        if row["lower"] == "NA":
            check(key not in ranges and row["n_pass"] == "0", f"Nonempty run {key}")
        else:
            iv = ranges[key]
            check(iv["admission"] == expected and iv["lower"] == row["lower"] and iv["upper"] == row["upper"]
                  and 1 <= int(iv["first_index"]) <= int(iv["last_index"]) <= 100
                  and int(iv["last_index"]) - int(iv["first_index"]) + 1 == int(ref["n_pass"]),
                  f"Incorrect range {key}")
            figures["with_bounds"] += 1
            figures["with_bounds_source_only"] += expected == "SOURCE_ONLY"
    check(seen == data.keys() and len(ranges) == 565, "Output coverage differs")
    check(status == dict(NO_SHARED=39, SINGLE_VARIANT=26, GRID_REJECTED=199, EVALUATED=25437),
          f"Source grid outcomes differ. Check R version and rounding. {status}")
    check(admission == dict(UNAVAILABLE=264, SOURCE_ONLY=897, OK=24540), f"Different warnings {admission}")
    check(len(passing) == 12 and sum(passing.values()) == 68 and Counter(genes.values()) == {1:29, 2:9, 3:7},
          "Paper totals changed")
    check(other_ids == {"ENSG00000186889":2} and figures["passing_lower_below_1e_minus_6"] == 2
          and figures["with_bounds_source_only"] == 3 and figures["different_at_1e_minus_6_assumed_baseline"] == 2113
          and figures["with_bounds_at_1e_minus_6_assumed_baseline"] == 2113, "Prior comparison changed")
    totals = list(records(res / "summary.tsv"))
    check(len(totals) == 14 and totals[-1]["trait"] == "ALL", "Incorrect trait totals")
    for t in totals:
        name = t["trait"]
        if name == "ALL":
            check(int(t["passing_ids"]) == len(genes) and int(t["baseline_pass"]) == sum(passing.values())
                  and int(t["with_interval"]) == len(ranges) and t["paper_pass"] == "2", "Incorrect totals")
        else:
            check(t["rows"] == "1977" and int(t["baseline_pass"]) == passing[name], f"Incorrect counts for {name}")
    notes = (res / "WARNINGS.md").read_text(encoding="utf8")
    check(all(k in notes for k in ("PRIOR DISCREPANCY", "SOURCE_ONLY", "SINGLE_VARIANT", "NO_SHARED",
                                   "GRID_REJECTED")), "Missing recovery guidance")
    return dict(rows=len(seen), compared_calls=len(seen)-status["NO_SHARED"], status_counts=status,
                admission=admission, summary=figures, gene_count=len(genes), passes_by_trait=passing,
                three_traits=sum(x==3 for x in genes.values()), max_abs_error=max_abs)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    for name in ("inputs", "java", "jar", "rscript", "report"):
        parser.add_argument("--" + name, required=True, type=lambda x: Path(x).resolve())
    args = parser.parse_args()
    try:
        check(not args.report.exists(), "Choose a new report path")
        with TemporaryDirectory() as directory:
            folder = Path(directory).resolve()
            inner, source, data = prepare(folder, args.inputs)
            # The source file is pinned before any R evaluation. Never run the authors' study loop.
            local = folder / "analysis.R"
            local.write_bytes(source.read_bytes())
            verified(local, PINS["files"]["analysis.R"])
            runtime = run(folder, [args.rscript, "--vanilla", BASE / "reference.R", local,
                                   folder / "input.tsv", folder / "oracle.tsv"])
            run(folder, [args.java, "-Xmx512m", "-jar", args.jar, "coloc-signals", "intervals",
                         "--format", "p201", "--summary", inner, "--out", folder / "result",
                         "--no-config", "--no-log"])
            report = dict(status="PASS", jar_sha256=digest(args.jar), inputs_sha256=digest(BASE / "inputs.json"),
                          reference_sha256=digest(BASE / "reference.R"), runtime=runtime,
                          comparison=compare(folder, data))
        with args.report.open("x", encoding="utf8") as output:
            json.dump(report, output, sort_keys=True, indent=2)
            output.write("\n")
        print("PASS. 25,701 rows checked. Inspect the 264 unavailable grids and 897 source-only results.")
        return 0
    except FileNotFoundError as exc:
        print("SKIP3. Restore the study inputs, Java and R dependencies listed in the guide.", exc, file=sys.stderr)
        return 3
    except (KeyError, ValueError, OSError, subprocess.TimeoutExpired, zipfile.BadZipFile) as exc:
        print("FAIL2. Check input digests, R version, dependencies, rounding and output path.", exc, file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
