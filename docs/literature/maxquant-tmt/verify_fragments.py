"""Check the packaged P144 fragment workflow against the pinned public PXD057390 exports."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


PINS = Path(__file__).with_name("sources.json")
COUNTS = ("ions", "matched", "discrepancies", "ambiguous", "unsupported", "inconsistent_ppm")
INPUT = ("id", "Sequence", "All scores", "All sequences", "All modified sequences", "Score",
         "Delta score", "Number of matches", "Matches", "Masses", "Mass deviations [Da]",
         "Mass deviations [ppm]", "Intensities")
OUTPUT = ("id", "sequence", "leading_score", "reported_delta", "calculated_delta", "delta_status",
          "positional_delta", "positional_match", "y1_mz") + COUNTS
# Residue + water + proton. The deposited Lys label has the TMT10plex mass (Unimod 737).
Y1 = {"K": 128.094963015 + 229.162932 + 18.010564684 + 1.007276467,
      "R": 156.101111050 + 18.010564684 + 1.007276467}


class Failure(Exception):
    """Safe to print. Keep sample labels, paths and the contents of failed cells private."""


def require(condition, message):
    if not condition:
        raise Failure(message)


def digest(path, compressed=False):
    h = hashlib.sha256()
    with (gzip.open if compressed else open)(path, "rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def source(path):
    reader = gzip.open if path.suffix.lower() == ".gz" else open
    return reader(path, "rt", encoding="utf-8-sig", newline="")


def run(args, work, label, msms, expected):
    out = work / label
    cmd = [args.java, "-Xmx2g", "-XX:ActiveProcessorCount=2", "-jar", args.jar,
           "maxquant-tmt", "fragments", "--msms", msms, "--mqpar", args.mqpar,
           "--out", out, "--no-log", "--no-config"]
    proc = subprocess.run(cmd, cwd=work, stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                          stderr=subprocess.DEVNULL, timeout=900)
    require(proc.returncode == expected, f"Unexpected {label} exit code {proc.returncode}. Check the JAR and Java 17+.")
    require((out / "analysis-status.json").is_file() and (out / "WARNINGS.md").is_file(),
            "Missing status or warnings in the " + label + " run.")
    status = json.loads((out / "analysis-status.json").read_text(encoding="utf-8"))
    require(status == {"status": {0: "completed", 2: "failed", 3: "skipped"}[expected],
                       "exit_code": expected}, "Incorrect " + label + " terminal status.")
    warnings = (out / "WARNINGS.md").read_text(encoding="utf-8")
    if expected:
        require({2: "FAIL2", 3: "SKIP3"}[expected] in warnings, "No corrective warning for " + label + ".")
        require(not any((out / name).exists() for name in ("psm.tsv", "exceptions.tsv", "summary.tsv")),
                "Partial tables were published after " + label + ".")
    else:
        require("licensed" in warnings.lower() and "skip" in warnings.lower(), "Missing licensed search warning.")
        require(all((out / name).is_file() for name in ("psm.tsv", "exceptions.tsv", "summary.tsv")),
                "Missing fragment result table.")
    return out


def controls(args, work):
    # Keep all other fields from the actual first PSM intact. No synthetic study results.
    with source(args.msms) as stream:
        table = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
        header, original = next(table), next(table)
    for name, field in (("bad-fragment-array", "Mass deviations [ppm]"), ("bad-score-array", "All scores")):
        row = original.copy()
        col = header.index(field)
        require(";" in row[col], "Unexpected P144 control row.")
        row[col] = row[col].rsplit(";", 1)[0]
        path = work / (name + ".txt")
        path.write_text("\t".join(header) + "\n" + "\t".join(row) + "\n", encoding="utf-8")
        run(args, work, name, path, 2)
    run(args, work, "absent", work / "absent.txt", 3)
    return {"truncated_fragments": "FAIL2", "truncated_scores": "FAIL2", "absent_msms": "SKIP3"}


def records(stream, keys):
    table = csv.reader(stream, delimiter="\t", quoting=csv.QUOTE_NONE)
    header = next(table)
    require(len(set(header)) == len(header) and set(keys) <= set(header), "Incorrect TSV header.")
    indexes = [header.index(k) for k in keys]
    for row in table:
        require(len(row) == len(header), "Inconsistent TSV width.")
        yield {key: row[i] for key, i in zip(keys, indexes)}


def equal(text, value):
    return math.isclose(float(text), value, rel_tol=1e-12, abs_tol=1e-10)


def compare_scores(raw, psm, totals, detail):
    seq = raw["Sequence"]
    names = raw["All sequences"].split(";")
    scores = list(map(float, raw["All scores"].split(";")))
    require(len(scores) == len(names) == len(raw["All modified sequences"].split(";")),
            "Candidate arrays are not parallel.")
    reported = float(raw["Delta score"])
    require(equal(psm["reported_delta"], reported) and equal(psm["leading_score"], scores[0]),
            "Leading or reported score differs.")
    other = [score for name, score in zip(names, scores) if name != seq]
    if names[0] != seq:
        expected = "LEADER_MISMATCH"
        totals["leader_mismatch"] += 1
    elif not other:
        expected = "NO_DISTINCT_RUNNER_UP"
        totals["no_distinct_runner_up"] += 1
        detail["no_runner_delta_equals_printed_score"] += reported == float(raw["Score"])
    else:
        # Highest-scoring alternative and the first listed alternative can differ.
        delta = scores[0] - max(other)
        positional = scores[0] - other[0]
        agree = abs(reported - delta) <= 0.005
        positional_agree = abs(reported - positional) <= 0.005
        require(equal(psm["calculated_delta"], delta) and equal(psm["positional_delta"], positional),
                "Delta reconstruction differs.")
        require(psm["positional_match"] == str(positional_agree).lower(), "Positional comparison differs.")
        expected = "OK" if agree else "DISCREPANCY"
        totals["delta_compared"] += 1
        totals["delta_discrepancies"] += not agree
        detail["different_alternative_scores"] += positional != delta
        detail["positional_discrepancies"] += not positional_agree
    if expected in ("LEADER_MISMATCH", "NO_DISTINCT_RUNNER_UP"):
        require(not any(psm[k] for k in ("calculated_delta", "positional_delta", "positional_match")),
                "Calculation reported without an eligible alternative.")
    require(psm["delta_status"] == expected, "Delta status differs.")


def compare_ions(raw, psm, totals, detail):
    ions = raw["Matches"].split(";") if raw["Matches"] else []
    n = len(ions)
    require(n == int(raw["Number of matches"]) == int(psm["ions"]), "Ion count differs.")
    fields = ("Masses", "Mass deviations [Da]", "Mass deviations [ppm]")
    mz, errors, ppm = [raw[k].split(";") if raw[k] else [] for k in fields]
    require(n == len(mz) == len(errors) == len(ppm) == (raw["Intensities"].count(";") + 1 if raw["Intensities"] else 0),
            "Fragment arrays are not parallel.")
    bad = 0
    for mass, da, reported in zip(mz, errors, ppm):
        # Fragment deviation is theoretical minus observed in this deposit.
        difference = abs(float(reported) - 1e6 * float(da) / float(mass))
        bad += not (difference <= 1e-7)
    require(bad == int(psm["inconsistent_ppm"]), "Signed ppm count differs.")
    totals["inconsistent_ppm"] += bad
    totals["ions"] += n
    classified = [int(psm[k]) for k in COUNTS[1:5]]
    require(sum(classified) == n and min(classified) >= 0, "Fragment classes do not cover all ions.")
    for key, count in zip(COUNTS[1:5], classified):
        totals[key] += count

    terminal = raw["Sequence"][-1]
    if "y1" in ions and terminal in Y1:
        i = ions.index("y1")
        predicted = Y1[terminal]
        require(abs(float(psm["y1_mz"]) - predicted) <= 0.0001, "Terminal fragment prediction differs.")
        detail["y1_" + terminal + "_checked"] += 1
        observed_prediction = float(mz[i]) + float(errors[i])
        detail["y1_" + terminal + "_outside_tolerance"] += abs(observed_prediction - predicted) > 0.0001
    elif "y1" not in ions:
        require(psm["y1_mz"] == "", "Unexpected terminal fragment prediction.")


def check_examples(row):
    # Pinned positive, blocked-N-terminus and single-candidate controls.
    if row["id"] == "0":
        require(row["Matches"].split(";")[0] == "y1" and row["Sequence"].endswith("K")
                and equal(row["Masses"].split(";")[0], 376.275209251723)
                and equal(row["Mass deviations [Da]"].split(";")[0], 0.00052705987684476)
                and equal(row["Delta score"], 41.932), "The first P144 spectrum changed.")
    elif row["id"] == "1":
        require(row["Sequence"].endswith("R") and "Acetyl (Protein N-term)" in row["All modified sequences"],
                "The P144 N-acetylated example changed.")
    elif row["id"] == "185":
        require(equal(row["All scores"], 138.395698503842) and equal(row["Delta score"], 138.4),
                "The single-candidate example changed.")


def compare(args, out):
    metrics = ("psms", *COUNTS, "delta_compared", "delta_discrepancies", "no_distinct_runner_up", "leader_mismatch")
    totals, detail = Counter(dict.fromkeys(metrics, 0)), Counter()
    with source(args.msms) as data, source(out / "psm.tsv") as result:
        for raw, psm in zip(records(data, INPUT), records(result, OUTPUT), strict=True):
            require(raw["id"] == psm["id"] == str(totals["psms"]) and raw["Sequence"] == psm["sequence"],
                    "PSM order, identity or sequence differs.")
            check_examples(raw)
            compare_scores(raw, psm, totals, detail)
            compare_ions(raw, psm, totals, detail)
            totals["psms"] += 1
    require(totals["psms"] == 335307, "Incomplete P144 comparison.")
    require(detail["y1_K_checked"] and detail["y1_R_checked"], "No terminal K or R controls.")
    summary = {}
    with source(out / "summary.tsv") as stream:
        for row in records(stream, ("metric", "value")):
            require(row["metric"] not in summary, "Duplicate summary metric.")
            summary[row["metric"]] = row["value"]
    for key in metrics:
        require(key in summary and int(summary[key]) == totals[key], "Summary differs for " + key + ".")
    return {"totals": dict(totals), "independent_checks": dict(detail),
            "output_sha256": {f: digest(out / f) for f in ("psm.tsv", "exceptions.tsv", "summary.tsv")}}


def verify(args):
    require(args.out.suffix.lower() == ".json" and not args.out.exists() and not args.out.is_symlink()
            and args.out.parent.is_dir(), "Choose a new --out NEW.json in an existing folder.")
    java = shutil.which(args.java)
    if java is None or not all(p.is_file() for p in (args.jar, args.msms, args.mqpar, PINS)):
        raise FileNotFoundError
    args.java = Path(java).resolve(strict=True)
    args.jar, args.msms, args.mqpar = (p.resolve(strict=True) for p in (args.jar, args.msms, args.mqpar))
    pins = json.loads(PINS.read_text(encoding="utf-8"))
    require(pins["accession"] == "PXD057390" and pins["version"] == "1.6.14.0", "Wrong source manifest.")
    checksums = {}
    for name, path in (("msms.txt", args.msms), ("mqpar.xml", args.mqpar)):
        checksums[name] = digest(path, path.suffix.lower() == ".gz")
        require(checksums[name] == pins["files"][name]["sha256"], "Restore the exact published " + name + ".")
    with tempfile.TemporaryDirectory(prefix="p144-fragments-") as tmp:
        work = Path(tmp).resolve()
        if args.mqpar.suffix.lower() == ".gz":
            xml = work / "mqpar.xml"
            with gzip.open(args.mqpar, "rb") as settings:
                xml.write_bytes(settings.read())
            args.mqpar = xml
        control_results = controls(args, work)
        out = run(args, work, "published", args.msms, 0)
        report = compare(args, out)
    report.update(status="PASS", accession=pins["accession"], version=pins["version"], controls=control_results,
                  input_sha256=checksums, sources_sha256=digest(PINS), jar_sha256=digest(args.jar),
                  verifier_sha256=digest(Path(__file__)),
                  scope="Published PSM export checks. Licensed search skipped. Source discrepancies retained.")
    encoded = json.dumps(report, indent=2, sort_keys=True, allow_nan=False)
    with args.out.open("x", encoding="utf-8") as f:
        f.write(encoded + "\n")
    totals = report["totals"]
    print(f"PASS. Checked {totals['psms']:,} PSMs, {totals['ions']:,} ions and three failure controls.")
    print(f"WARNING. Licensed search skipped. Review {totals['delta_discrepancies']:,} Delta disagreements, "
          f"{totals['no_distinct_runner_up']:,} missing alternatives, {totals['leader_mismatch']:,} leader mismatches "
          f"and {totals['discrepancies']:,} fragment disagreements in the report.", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for option in ("jar", "msms", "mqpar", "out"):
        parser.add_argument("--" + option, type=Path, required=True)
    try:
        verify(parser.parse_args())
    except (FileNotFoundError, PermissionError):
        print("SKIP3. Supply readable pinned P144 files, sources.json, Java 17+, the JAR and a writable destination.",
              file=sys.stderr)
        return 3
    except Failure as exc:
        print("FAIL2.", exc, "Check the packaged fragments command and the pinned exports.", file=sys.stderr)
        return 2
    except (OSError, ValueError, KeyError, IndexError, StopIteration, TypeError, ArithmeticError,
            csv.Error, EOFError, subprocess.SubprocessError):
        print("FAIL2. Check the packaged command, file formats, array lengths and PSM coverage.", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
