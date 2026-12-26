"""Check signed-Z and literal forward-allele input with Python 3.11+.

P077 gives aggregate estimates. A one-file run uses artificial unit weights.
All multi-cohort rows and weights are synthetic. P199 weights are unknown.
"""
import argparse
from collections import Counter
import csv
import json
import math
from pathlib import Path
import shutil
import subprocess
import xml.etree.ElementTree as ET
import zipfile

from check_p077 import check

Z_HEADER = "MARKER ALLELE1 ALLELE2 Z N FREQ STRAND"
BETA_HEADER = "MARKER ALLELE1 ALLELE2 EFFECT PVALUE N STDERR FREQ STRAND"
THRESHOLD = 5e-8
TOL = 5e-11


def require(ok, message):
    if not ok:
        raise ValueError(message)


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def run(args, folder, files, stderr=False, gc=None):
    dest = args.out / folder
    options = ["--scheme", "stderr"] if stderr else ["--scheme", "samplesize", "--statistic", "z"]
    if gc is not None:
        options += ["--gc", ",".join(map(str, gc))]
    subprocess.run([args.java, "-jar", args.jar, "metal-native", *options, "--alleles", "forward",
                    "--inputs", *files, "--out", dest, "--no-config", "--no-log"],
                   check=True, timeout=180, cwd=args.out)
    status = json.loads((dest / "analysis-status.json").read_text(encoding="utf-8"))
    require(status["exit_code"] == 0, f"Unsuccessful {folder} run")
    rows = {}
    with (dest / "primary.tsv").open(encoding="utf-8-sig", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            marker = row["MarkerName"]
            require(marker and marker not in rows and None not in row and None not in row.values(),
                    f"Duplicate marker or ragged record in {folder} at {marker}")
            rows[marker] = row
    return rows


def compare(errors, row, field, expected):
    actual = float(row[field])
    require(math.isclose(actual, expected, rel_tol=TOL, abs_tol=TOL),
            f"{row['MarkerName']} {field} is {actual}, expected {expected}")
    errors[field] = max(errors.get(field, 0.0), abs(actual - expected))


def direction(z):
    return "+" if z > 0 else "-" if z < 0 else "0"


def alleles(row, pair):
    expected = sorted(a.lower() for a in pair)
    require([row["Allele1"], row["Allele2"]] == expected, f"Allele mismatch at {row['MarkerName']}")


def published(args):
    source = check(args.workbook)
    rows = source["results"]
    indels = {"rs10631913": ["G", "GAC"], "rs1555565049": ["T", "TA"]}
    require({r["marker"]: r["alleles"] for r in rows if r["marker"] in source["indels"]} == indels,
            "Unexpected P077 multibase alleles")
    zin, binp = args.out / "p077-z.tsv", args.out / "p077-stderr.tsv"
    write(zin, Z_HEADER, ((r["marker"], *r["alleles"], r["beta"] / r["se"], 1, "-", "+") for r in rows))
    write(binp, BETA_HEADER, ((r["marker"], *r["alleles"], r["beta"], "-", 1, r["se"], "-", "+")
                              for r in rows))
    zrun = run(args, "p077-z", [zin])
    brun = run(args, "p077-stderr", [binp], stderr=True)
    require(zrun.keys() == brun.keys() == {r["marker"] for r in rows}, "P077 marker set changed")
    results, changes = [], []
    errors = {"signed_z": {}, "stderr": {}}
    swapped = 0
    cutoff = math.log10(THRESHOLD)
    for r in rows:
        marker = r["marker"]
        a, b = r["alleles"]
        flip = a.lower() > b.lower()
        swapped += flip
        effect = -r["beta"] if flip else r["beta"]
        expected = effect / r["se"]
        lp = math.log10(r["calculated_p"])
        for name, row in (("signed_z", zrun[marker]), ("stderr", brun[marker])):
            alleles(row, (a, b))
            require(row["Direction"] == direction(expected) and row["Freq1"] == "NA",
                    f"Direction or absent frequency at {marker}")
            for field, target in (("Zscore", expected), ("log10P", lp), ("DeclaredN", 1), ("HetDf", 0)):
                compare(errors[name], row, field, target)
            require((float(row["log10P"]) < cutoff) == (r["calculated_p"] < THRESHOLD),
                    f"Threshold disagreement at {marker}")
        compare(errors["signed_z"], zrun[marker], "Weight", 1)
        compare(errors["stderr"], brun[marker], "Effect", effect)
        compare(errors["stderr"], brun[marker], "StdErr", r["se"])
        actual = float(zrun[marker]["log10P"])
        if (actual < cutoff) != (r["reported_p"] < THRESHOLD):
            changes.append(marker)
        results.append((marker, r["locus"], a, b, *sorted([a.lower(), b.lower()]), flip,
                        zrun[marker]["Zscore"], brun[marker]["Zscore"], r["reported_p"],
                        r["calculated_p"], actual, actual - math.log10(r["reported_p"])))
    require(changes == source["threshold_changes"], "Unexpected P077 decisions")
    write(args.out / "p077.tsv",
          "marker locus published_a1 published_a0 aligned_a1 aligned_a2 swapped signed_z stderr_z "
          "reported_p beta_se_p java_log10_p delta_reported_log10_p", results)
    worst = max(results, key=lambda x: abs(x[-1]))
    return dict(source=source["source"], workbook_sha256=source["sha256"], rows=len(rows),
                scope="One aggregate file per mode with synthetic N=1. No participant counts or cohort fit inferred.",
                swaps=swapped, indels=indels, reported_significant=source["reported_significant"],
                recalculated_significant=source["recalculated_significant"], threshold_changes=changes,
                largest_abs_delta_log10_p_marker=worst[0], largest_abs_delta_log10_p=abs(worst[-1]),
                maximum_absolute_errors=errors)


def log_two_sided(z):
    x = abs(z)
    if x < 35:
        return math.log10(math.erfc(x / math.sqrt(2)))
    # Normal tail expansion keeps the synthetic extreme in log space.
    term = 1.0
    terms = [term]
    for k in range(1, 9):
        term *= -(2 * k - 1) / (x * x)
        terms.append(term)
    return (-x*x/2 - math.log(x) + .5 * math.log(2 / math.pi) + math.log(math.fsum(terms))) / math.log(10)


def synthetic(args):
    files = [args.out / "cohort-n.tsv", args.out / "cohort-counts.tsv"]
    first, second = [], []
    pairs = [("C", "A"), ("A", "ACG"), ("GTT", "G"), ("AA", "CT"), ("T", "G"), ("AC", "AGT")]
    for i in range(144):
        marker = f"m{i:03}"
        a, b = pairs[i % len(pairs)]
        if i % 11:
            first.append((marker, a, b, (i % 29 - 14) / 3, 100 + 1.25 * i, (i % 43) / 50, "+"))
        if i % 7 or not i % 11:
            second.append((marker, b, a, (i % 31 - 15) / 4, 75 + i, 250 + 2*i, 1 - (i % 47) / 50, "+"))
    first.append(("extreme", "GCA", "G", 45, 200, .12, "+"))
    write(files[0], Z_HEADER, first)
    write(files[1], Z_HEADER.replace(" N ", " CASES CONTROLS "), reversed(second))
    left = {r[0]: r for r in first}
    right = {r[0]: r for r in second}
    controls = {}
    for name, gc in (("synthetic", None), ("synthetic-gc", (1.44, 2.25))):
        estimates = run(args, name, files, gc=gc)
        require(estimates.keys() == left.keys() | right.keys(), "Synthetic union changed")
        errors, coverage = {}, Counter()
        for marker, row in estimates.items():
            contributions = []
            signs = ["?", "?"]
            for index, source in enumerate((left, right)):
                if marker not in source:
                    continue
                _, a, b, z, *counts, freq, _ = source[marker]
                alleles(row, (a, b))
                n = counts[0] if index == 0 else 4 / (1 / counts[0] + 1 / counts[1])
                if a > b:
                    z, freq = -z, 1 - freq
                signs[index] = direction(z)
                contributions.append((n, z / math.sqrt(gc[index] if gc else 1), freq))
            coverage["both" if len(contributions) == 2 else "n_only" if marker in left else "counts_only"] += 1
            require(row["Direction"] == "".join(signs), f"Check direction at {marker}")
            n = math.fsum(w for w, _, _ in contributions)
            z = math.fsum(math.sqrt(w) * value for w, value, _ in contributions) / math.sqrt(n)
            freq = math.fsum(w * f for w, _, f in contributions) / n
            deviation = math.sqrt(math.fsum(w * (f - freq)**2 for w, _, f in contributions) / n)
            q = math.fsum((value - math.sqrt(w / n) * z)**2 for w, value, _ in contributions)
            df = len(contributions) - 1
            expected = dict(Weight=n, DeclaredN=n, Zscore=z, log10P=log_two_sided(z),
                            Freq1=freq, FreqSE=deviation, MinFreq=min(r[2] for r in contributions),
                            MaxFreq=max(r[2] for r in contributions), HetChiSq=q, HetDf=df,
                            HetISq=100 * (q - df) / q if df and q > df else 0,
                            log10HetP=log_two_sided(math.sqrt(q)) if df and q >= 1e-7 else 0)
            for field, target in expected.items():
                compare(errors, row, field, target)
        controls[name] = dict(rows=len(estimates), coverage=dict(coverage), gc=gc or "off",
                              extreme_log10_p=float(estimates["extreme"]["log10P"]),
                              maximum_absolute_errors=errors)
    return controls


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    for name in ("jar", "workbook", "out"):
        parser.add_argument("--" + name, required=True, type=lambda path: Path(path).resolve())
    args = parser.parse_args()
    try:
        args.java = Path(shutil.which(args.java) or args.java).resolve(strict=True)
        if not args.jar.is_file():
            raise FileNotFoundError(args.jar)
        args.out.mkdir(parents=True, exist_ok=False)
        report = dict(tolerance=TOL, threshold=THRESHOLD, p077=published(args), controls=synthetic(args),
                      p199="Synthetic signed-Z controls only. Historical weighting and cohort inputs are unknown.")
        with (args.out / "comparison.json").open("x", encoding="utf-8", newline="\n") as handle:
            json.dump(report, handle, indent=2, sort_keys=True, allow_nan=False)
            handle.write("\n")
    except (FileNotFoundError, PermissionError, subprocess.CalledProcessError) as exc:
        if isinstance(exc, subprocess.CalledProcessError) and exc.returncode != 3:
            parser.exit(2, f"FAIL2. {exc}. Inspect Java diagnostics and retry in a fresh directory.\n")
        parser.exit(3, f"SKIP3. {exc}. Restore the workbook, Java, JAR and access, then retry.\n")
    except (ValueError, ArithmeticError, KeyError, OSError, csv.Error, ET.ParseError, zipfile.BadZipFile,
            subprocess.TimeoutExpired) as exc:
        parser.exit(2, f"FAIL2. {exc}. Check the workbook and input modes. Use a fresh output directory.\n")
    print("PASS. Checked both input modes for 92 P077 loci and two synthetic cohort fits.")
    print("WARNING. Retain reported P values. No historical cohort analysis was reproduced.")


if __name__ == "__main__":
    main()
