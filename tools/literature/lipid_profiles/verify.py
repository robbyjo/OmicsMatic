#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Offline comparison of lipid-heatmap profiles with base R on two R034 panels and a control."""
import argparse
from collections import Counter
import csv
from fractions import Fraction
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from zipfile import ZipFile

PIN = "c33fae880d0ccdf7fea20154cf8168b3e3b0d029e8d39dec621260198736e862"
TRAITS = ("ApoB", "XS-VLDL-P", "IDL-P", "S-LDL-P")
REFERENCE = Path(__file__).resolve().with_name("reference.R")
TOL = 1e-12


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def write(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(header.split())
        writer.writerows(rows)


def read(path, header):
    with path.open(encoding="utf-8", newline="") as src:
        table = csv.DictReader(src, delimiter="\t")
        require(table.fieldnames == header.split(), f"Unexpected {path.name} header")
        return list(table)


def sheet(book, strings, number, columns):
    # Only the two pinned worksheets are read. Preserve blank Excel cells by column label.
    with book.open(f"xl/worksheets/sheet{number}.xml") as src:
        for _, row in ET.iterparse(src, events=("end",)):
            if not row.tag.endswith("}row"):
                continue
            cells = {}
            if int(row.get("r")) > 2:
                for cell in row.findall("{*}c"):
                    col = cell.get("r").rstrip("0123456789")
                    if col not in columns or len(col) != 1:
                        continue
                    value = cell.findtext("{*}v")
                    if value:
                        cells[col] = strings[int(value)] if cell.get("t") == "s" else value
                yield tuple(cells.get(c, "NA") for c in columns)
            row.clear()


def panels(workbook):
    with workbook.open("rb") as handle:
        require(hashlib.file_digest(handle, "sha256").hexdigest() == PIN, "Restore the original R034 workbook")
    with ZipFile(workbook) as book:
        shared = ET.fromstring(book.read("xl/sharedStrings.xml"))
        strings = ["".join(t.text or "" for t in cell.findall(".//{*}t")) for cell in shared]
        groups = {}
        for region, trait, snp, a1, a2, value in sheet(book, strings, 5, "AEGIJL"):
            if trait not in TRAITS:
                continue
            key = (snp, a1, a2)
            locus, vector = groups.setdefault(key, (region, {}))
            require(region == locus and trait not in vector, "Conflicting S5 region or duplicate association")
            if value != "NA":
                vector[trait] = float(value)
        complete = {k: v for k, v in groups.items() if len(v[1]) == len(TRAITS)}
        require(len(complete) == len({k[0] for k in complete}) == 16, "Expected 16 complete S5 profiles")
        s5, targets = {}, {}
        for (snp, a1, a2), (region, effects) in complete.items():
            targets[snp] = (region, a1.upper(), a2.upper())
            s5[snp] = (region, tuple(effects[t] for t in TRAITS))
        # Compare full lead-variant IDs and the published metabolite, never rsID alone.
        lookups = {}
        for region, trait, snp, phenotype, ref, alt, value in sheet(book, strings, 8, "ABCEFGI"):
            if snp not in targets or trait not in TRAITS:
                continue
            require((snp, trait) not in lookups, "Duplicate S8 association")
            lookups[snp, trait] = (region, phenotype, ref.upper(), alt.upper(), value)

    s8, audit = {}, []
    counts = Counter()
    for snp, (region, a1, a2) in targets.items():
        effects = []
        for trait in TRAITS:
            locus, phenotype, ref, alt, value = lookups.get((snp, trait), ("NA",) * 5)
            if "NA" in (locus, phenotype, alt, ref, value):
                action = "missing"
            elif locus != region or phenotype != trait.replace("-", "_") or (alt, ref) not in ((a1, a2), (a2, a1)):
                action = "incompatible"
            else:
                action = "direct" if alt == a1 else "reversed"
                effects.append(float(value) if alt == a1 else -float(value))
            counts[action] += 1
            audit.append((snp, region, trait, a1, a2, alt, ref, action))
        if len(effects) == len(TRAITS):
            s8[snp] = (region, tuple(effects))
    require(len(s8) >= 2, "Insufficient complete aligned S8 profiles")
    stats = dict(candidate_profiles=len(s5), dropped_profiles=len(s5) - len(s8),
                 **{action + "_effects": counts[action] for action in ("direct", "reversed", "missing", "incompatible")})
    return s5, s8, audit, stats, len(groups)


def synthetic():
    return {"base": ("A", (1, -1, 0, 0)), "boundary": ("A", (1, 0, -1, 0)),
            "opposite": ("A", (.5, 1, .75, .75)), "flipped": ("A", (-2, 2, 0, 0)),
            "constant": ("A", (1, 1, 1, 1))}


def above_half(r, a, b):
    if abs(r - .5) > TOL:
        return r > .5
    # Re-evaluate the threshold with exact arithmetic. Positive row scaling cancels.
    def centered(values):
        x = [Fraction(str(v)) * (1 if values[0] > 0 else -1) for v in values]
        return [len(x) * t - sum(x) for t in x]
    x, y = centered(a), centered(b)
    cross = sum(v * w for v, w in zip(x, y, strict=True))
    return cross > 0 and 4 * cross**2 > sum(v * v for v in x) * sum(w * w for w in y)


def compare(args, name, panel):
    folder = args.out / name
    folder.mkdir()
    betas, mapping = folder / "betas.tsv", folder / "regions.tsv"
    java, reference = folder / "java", folder / "reference"
    header = "SNP " + " ".join(TRAITS)
    require(all(x[0] != 0 and all(map(math.isfinite, x)) for _, x in panel.values()), f"{name} missing or zero ApoB")
    write(betas, header, ((snp, *x) for snp, (_, x) in panel.items()))
    write(mapping, "SNP region", ((snp, panel[snp][0]) for snp in reversed(panel)))
    subprocess.run([args.java, "-jar", args.jar, "lipid-heatmap", "profiles", "--input", betas,
                    "--regions", mapping, "--out", java, "--no-config", "--no-log"],
                   check=True, timeout=120, cwd=folder)
    require(json.loads((java / "analysis-status.json").read_text(encoding="utf-8"))["exit_code"] == 0,
            f"{name} did not complete")
    subprocess.run([args.rscript, "--vanilla", REFERENCE, betas, reference], check=True, timeout=90, cwd=folder)
    errors, statuses = Counter(), Counter()

    def check(field, actual, expected):
        delta = abs(float(actual) - float(expected))
        require(delta <= TOL, f"{name} {field} absolute difference {delta}")
        errors[field] = max(errors[field], delta)

    actual = read(java / "scaled.tsv", header)
    expected = read(reference / "scaled.tsv", header)
    for snp, a, e in zip(panel, actual, expected, strict=True):
        require(a["SNP"] == e["SNP"] == snp, f"{name} scaling order")
        for trait in TRAITS:
            check("scaled", a[trait], e[trait])
    marks = [(snp, t, abs(v), x[0] < 0) for snp, (_, x) in panel.items()
             for t, v in zip(TRAITS, x, strict=True) if abs(v) == max(map(abs, x))]
    maxima = read(java / "maxima.tsv", "SNP trait absolute_max flipped")
    for a, (snp, trait, magnitude, flip) in zip(maxima, marks, strict=True):
        require((a["SNP"], a["trait"], a["flipped"]) == (snp, trait, str(flip).lower()), f"{name} maxima")
        check("absolute_max", a["absolute_max"], magnitude)

    actual = read(java / "profiles.tsv", "SNP1 SNP2 traits pearson similar region1 region2 status")
    expected = read(reference / "profiles.tsv", "SNP1 SNP2 pearson")
    above = negative = within = 0
    for (s1, s2), a, e in zip(combinations(panel, 2), actual, expected, strict=True):
        (r1, x), (r2, y) = panel[s1], panel[s2]
        require((a["SNP1"], a["SNP2"]) == (e["SNP1"], e["SNP2"]) == (s1, s2)
                and int(a["traits"]) == len(TRAITS) and (a["region1"], a["region2"]) == (r1, r2),
                f"{name} pair order, trait count or regions")
        within += r1 == r2
        if e["pearson"] == "NA":
            require(a["pearson"] == "NA", f"{name} constant correlation")
            similar, status = "NA", "CONSTANT"
        else:
            r = float(e["pearson"])
            check("pearson", a["pearson"], r)
            require((float(a["pearson"]) < 0) == (r < 0), f"{name} correlation sign")
            passed = above_half(r, x, y)
            above += passed
            negative += r < 0
            similar = str(passed).lower()
            status = "DIFFERENT_REGION" if r1 != r2 else "SIMILAR" if passed else "NOT_SIMILAR"
        require((a["similar"], a["status"]) == (similar, status), f"{name} classification {s1} {s2}")
        statuses[status] += 1
    if name == "synthetic":
        require(abs(float(expected[0]["pearson"]) - .5) <= TOL and actual[0]["similar"] == "false"
                and abs(float(expected[1]["pearson"]) + 1) <= TOL and actual[1]["similar"] == "false"
                and actual[2]["similar"] == "true", "Strict threshold or direction control failed")
    return dict(profiles=len(panel), pairs=len(actual), regions=len({v[0] for v in panel.values()}),
                flipped=sum(x[0] < 0 for _, x in panel.values()), maxima=len(marks),
                within_region_pairs=within, above_half=above, negative=negative,
                statuses=dict(statuses), maximum_absolute_errors=dict(errors))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--java", default="java")
    parser.add_argument("--rscript", default="Rscript")
    for name in ("workbook", "jar", "out"):
        parser.add_argument("--" + name, type=lambda p: Path(p).resolve(), required=True)
    args = parser.parse_args()
    args.java = Path(shutil.which(args.java) or args.java).resolve(strict=True)
    args.rscript = Path(shutil.which(args.rscript) or args.rscript).resolve(strict=True)
    for path in (args.jar, args.workbook, REFERENCE):
        if not path.is_file():
            raise FileNotFoundError(path)
    args.out.mkdir(parents=True, exist_ok=False)
    s5, s8, audit, alignment, candidates = panels(args.workbook)
    write(args.out / "alignment.tsv", "SNP region trait allele1 allele2 alternate reference action", audit)
    reports = {}
    for name, panel in (("s5", s5), ("s8", s8), ("synthetic", synthetic())):
        result = compare(args, name, panel)
        reports[name] = result
        print(f"{name} verified {result['profiles']} profiles and {result['pairs']} pairs.", flush=True)
    reports["s5"].update(candidate_profiles=candidates, dropped_profiles=candidates - len(s5))
    reports["s8"].update(alignment)
    aggregate = {key: sum(r[key] for r in reports.values()) for key in
                 ("profiles", "pairs", "within_region_pairs", "above_half", "negative", "flipped", "maxima")}
    aggregate["maximum_absolute_errors"] = {
        key: max(r["maximum_absolute_errors"][key] for r in reports.values())
        for key in ("scaled", "absolute_max", "pearson")}
    report = dict(workbook_sha256=PIN, traits=TRAITS, absolute_tolerance=TOL, panels=reports,
                  aggregate=aggregate, imputed_effects=0)
    with (args.out / "comparison.json").open("x", encoding="utf-8", newline="\n") as dst:
        json.dump(report, dst, sort_keys=True, indent=2, allow_nan=False)
        dst.write("\n")
    print(f"PASS. Checked {aggregate['pairs']} signed correlations including the synthetic control.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, PermissionError, subprocess.CalledProcessError) as exc:
        if isinstance(exc, subprocess.CalledProcessError) and exc.returncode != 3:
            print(f"FAIL2. {exc}. Review engine diagnostics and retry with a new --out.", file=sys.stderr)
            sys.exit(2)
        print(f"SKIP3. {exc}. Restore the workbook, Java, JAR and Rscript and check access.", file=sys.stderr)
        sys.exit(3)
    except (ValueError, KeyError, ArithmeticError, OSError, subprocess.TimeoutExpired) as exc:
        print(f"FAIL2. {exc}. Check the workbook and Java build. Retry with a new --out.", file=sys.stderr)
        sys.exit(2)
