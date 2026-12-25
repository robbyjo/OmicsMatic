# SPDX-License-Identifier: GPL-3.0-or-later
"""Prepare unquoted MaxQuant TSV exports for the native maxlfq match command.

Supply original allPeptides.txt (m/z in Th, Retention time in minutes,
linear Intensity), evidence.txt and a design mapping run to sample, set and
positive fraction. The inputs must describe the same export. Do not rescale
or reformat them. Only measured coordinates are used for alignment.
"""

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys


DESIGN = ("run", "sample", "set", "fraction")
PEAKS = ("Raw file", "Charge", "m/z", "Retention time", "Intensity", "MS/MS IDs")
EVIDENCE = ("Raw file", "Charge", "Intensity", "MS/MS IDs", "MS/MS Count",
            "Type", "Reverse", "Potential contaminant", "Protein group IDs", "Mod. peptide ID")
HEADER = "id run sample set fraction charge mass time intensity protein feature".split()
NUMBER = re.compile(r"[+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?")


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def records(path, required):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        # Some MaxQuant intensity traces exceed csv.reader's per-field limit.
        # The export is unquoted. Preserve empty trailing fields and leave global limits unchanged.
        table = (line.rstrip("\r\n").split("\t") for line in stream)
        header = next(table, [])
        require(header and len(set(header)) == len(header) and all(header),
                f"{path.name}: supply a nonempty, unique TSV header")
        if required == DESIGN:
            require(tuple(header) == DESIGN, "Expected design columns run, sample, set, fraction in order")
        missing = [name for name in required if name not in header]
        require(not missing, f"{path.name}: restore original columns {missing}. Use minutes, Th and linear intensity")
        selected = list(required)
        if required == EVIDENCE and "Experiment" in header:
            selected.append("Experiment")
        indices = [header.index(k) for k in selected]
        for line, fields in enumerate(table, 2):
            loc = f"{path.name} line {line}"
            require(len(fields) == len(header), f"{loc}: expected {len(header)} unquoted tab-separated fields")
            yield loc, {k: fields[i] for k, i in zip(selected, indices)}


def identifier(text, loc):
    require(text and text == text.strip() and '"' not in text and text.isprintable(),
            f"{loc}: restore nonempty, unquoted, unpadded identifiers")
    return text


def integer(text, loc, minimum=1):
    require(text.isascii() and text.isdecimal() and minimum <= int(text) <= 2147483647,
            f"{loc}: expected an integer from {minimum} through 2147483647")
    return int(text)


def number(text, loc):
    require(NUMBER.fullmatch(text) and math.isfinite(float(text)), f"{loc}: expected a finite nonnegative number")
    return float(text)


def design_table(path):
    result = {}
    for loc, row in records(path, DESIGN):
        run = identifier(row["run"], loc)
        require(run not in result, f"{loc}: duplicate design run {run}")
        result[run] = (identifier(row["sample"], loc), identifier(row["set"], loc),
                       integer(row["fraction"], loc + " fraction"))
    require(result, "Supply one design row per raw run")
    return result


def run_key(row, design, loc):
    name = identifier(row["Raw file"], loc)
    require(name in design, f"{loc}: add the raw run {name} to the design")
    if row.get("Experiment"):
        require(row["Experiment"] == design[name][0], f"{loc}: Experiment disagrees with design sample for {name}")
    return name


def scans(text, loc):
    if text in ("", "-1"):
        return set()
    ids = text.split(";")
    require(all(s.isascii() and s.isdecimal() for s in ids), f"{loc}: check the MS/MS IDs")
    return set(ids)


def prepare(paths, destination, summary, warnings):
    design = design_table(paths["design"])
    peak_counts, evidence_counts, excluded = Counter(), Counter(), Counter()
    coordinates = []
    index = defaultdict(list)
    for loc, row in records(paths["peaks"], PEAKS):
        run = run_key(row, design, loc)
        charge = integer(row["Charge"], loc + " charge")
        mass = (number(row["m/z"], loc + " m/z") - 1.0072764666) * charge
        time = number(row["Retention time"], loc + " retention time in minutes")
        intensity = row["Intensity"]
        require(math.isfinite(mass) and mass > 0 and number(intensity, loc + " intensity") > 0,
                f"{loc}: restore a positive measured mass and linear peak intensity")
        scan = row["MS/MS IDs"]
        if scans(scan, loc):
            index[run, row["Charge"], intensity].append(len(coordinates))
        coordinates.append((run, charge, mass, time, intensity, scan))
        peak_counts[run] += 1
    require(coordinates, "No measured peaks. Restore allPeptides.txt")

    direct, blocked = {}, set()
    for loc, row in records(paths["evidence"], EVIDENCE):
        run = run_key(row, design, loc)
        evidence_counts[run] += 1
        intensity = row["Intensity"]
        value = number(intensity, loc + " intensity") if intensity else 0
        group = row["Protein group IDs"]
        if row["Type"] != "MULTI-MSMS":
            excluded["not_direct_type"] += 1
        elif row["Reverse"] or row["Potential contaminant"]:
            excluded["reverse_or_contaminant"] += 1
        elif not (group.isascii() and group.isdecimal()):
            excluded["no_single_protein_group"] += 1
        elif value == 0:
            excluded["zero_or_missing_intensity"] += 1
        else:
            integer(row["Charge"], loc + " charge")
            count = integer(row["MS/MS Count"], loc + " MS/MS Count", 0)
            ids = scans(row["MS/MS IDs"], loc)
            feature = row["Mod. peptide ID"]
            require(feature.isascii() and feature.isdecimal(), f"{loc}: restore a single Mod. peptide ID")
            if not count or not ids:
                excluded["no_tandem_support"] += 1
                continue
            # Do not round, normalize or reformat either join field.
            candidates = index.get((run, row["Charge"], intensity), ())
            hits = [i for i in candidates if ids.intersection(coordinates[i][5].split(";"))]
            if not hits:
                excluded["no_peak"] += 1
            elif len(hits) > 1:
                blocked.update(hits)
                excluded["ambiguous_join"] += 1
            elif hits[0] in direct:
                blocked.add(hits[0])
                excluded["multiple_evidence_rows"] += 1
            else:
                direct[hits[0]] = (group, feature)
    for i in blocked:
        direct.pop(i, None)
    labeled = Counter(coordinates[i][0] for i in direct)
    summary.update(peaks=len(coordinates), direct=len(direct), unlabeled=len(coordinates)-len(direct),
                   withheld_ambiguous_peaks=len(blocked), evidence_rows=sum(evidence_counts.values()),
                   excluded_evidence_rows=dict(excluded),
                   runs={r: dict(peaks=peak_counts[r], evidence=evidence_counts[r], direct=labeled[r])
                         for r in design})
    if blocked:
        warnings.append(f"Withheld {len(blocked)} peaks with ambiguous or repeated evidence. Resolve overlapping IDs before use.")
    for counts, reason in ((peak_counts, "measured peaks"), (evidence_counts, "evidence rows"), (labeled, "direct labels")):
        missing = sorted(set(design) - counts.keys())
        if missing:
            warnings.append(f"Missing {reason} for {len(missing)} runs. Check the export and design for {', '.join(missing)}.")
    if excluded:
        warnings.append("Review the excluded evidence counts in summary.json. Check export provenance for unmatched peaks.")
    warnings.append("Only direct evidence supplies labels. Review transfer errors separately. No transfer FDR is estimated.")
    with destination.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(HEADER)
        for i, (run, charge, mass, time, intensity, _) in enumerate(coordinates):
            writer.writerow((i, run, *design[run], charge, mass, time, intensity, *direct.get(i, ("", ""))))


def report(out, summary, warnings, status):
    summary.update(exit_code=status, warnings=warnings)
    (out/"summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    (out/"WARNINGS.md").write_text("# Preparation warnings\n\n" + "\n\n".join(warnings) + "\n", encoding="utf-8")
    for message in warnings:
        print(message, file=sys.stderr)
    return status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("peaks", "evidence", "design", "out"):
        parser.add_argument("--" + key, type=Path, required=True)
    args = parser.parse_args()
    paths = {k: getattr(args, k) for k in ("peaks", "evidence", "design")}
    out = args.out
    try:
        out.mkdir(parents=True, exist_ok=False)
    except OSError as error:
        print(f"FAIL2. Supply a new, writable output directory. {error}", file=sys.stderr)
        return 2
    staged = out/".features.partial"
    summary = dict(input_sha256={}, mass_unit="Da", time_unit="minutes", intensity_scale="linear")
    warnings = []
    try:
        try:
            for key, path in paths.items():
                if not path.is_file():
                    raise FileNotFoundError(f"Restore --{key} at {path}")
                summary["input_sha256"][key] = sha(path)
            prepare(paths, staged, summary, warnings)
            for key, path in paths.items():
                require(sha(path) == summary["input_sha256"][key], f"Input --{key} changed during processing")
            summary["features_sha256"] = sha(staged)
            report(out, summary, warnings, 0)
            staged.rename(out/"features.tsv")
            return 0
        except FileNotFoundError as error:
            return report(out, summary, [f"SKIP3. {error}. Restore the required files and retry in a new directory."], 3)
        except (ValueError, csv.Error, OSError) as error:
            return report(out, summary, [f"FAIL2. {error}. Correct the inputs or permissions and retry in a new directory."], 2)
    finally:
        if staged.exists():
            staged.unlink()


if __name__ == "__main__":
    sys.exit(main())
