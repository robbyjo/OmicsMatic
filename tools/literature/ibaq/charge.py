#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Verify iBAQ charge selection and missing denominators with public human measurements."""
import argparse
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import runpy
import subprocess
import tempfile
from xml.etree import ElementTree as ET
import zlib

HERE = Path(__file__).resolve().parent
PINS = HERE / "charge.json"
helpers = runpy.run_path(str(HERE / "evidence.py"))
require, sha, rows, by_id, blind = [helpers[k] for k in ("require", "sha", "rows", "by_id", "blind")]


def verify_inputs(source, pins, fetch):
    if fetch:
        restore = runpy.run_path(str(HERE.parent / "mqdesign" / "compare.py"))["restore"]
    for acc, pin in pins.items():
        for name, item in pin["files"].items():
            path = source / acc / name
            if fetch and not path.exists():
                path.parent.mkdir(parents=True, exist_ok=True)
                block = restore(name, item)
                if "crc32" in item:
                    require(f"{zlib.crc32(block):08x}" == item["crc32"], "Original archive CRC mismatch")
                with path.open("xb") as out:
                    out.write(block)
            require(path.is_file() and path.stat().st_size == item["bytes"] and sha(path) == item["sha256"],
                    f"Restore {acc}/{name} from the original deposit")


def close(x, y):
    return math.isclose(x, y, rel_tol=1e-4)


def reconstruct(source, pin):
    # Walk group links rather than the Java evidence-to-owner traversal.
    mode, rule = pin["assignment"], pin["charge"]
    params = (source / "parameters.txt").read_text(encoding="utf-8-sig").splitlines()
    require("Version\t" + pin["version"] in params and "iBAQ\tTrue" in params and
            "Peptides used for protein quantification\t" + mode.title() in params, "Check assignment")
    require("Discard unmodified counterpart peptides\tTrue" in params and
            "Use only unmodified peptides and\tTrue" in params and
            "Modifications included in protein quantification\tOxidation (M);Acetyl (Protein N-term)" in params,
            "Unexpected modification settings")
    if "mqpar.xml" in pin["files"]:
        xml = ET.parse(source / "mqpar.xml")
        require(xml.findtext("ibaqChargeNormalization") == "True" and rule == "ge2-or-one", "Check XML flag")
        require(xml.findtext("maxQuantVersion") == pin["version"], "Check XML version")
    evidence = by_id(source / "evidence.txt")
    groups = by_id(source / "proteinGroups.txt")
    unique = set()
    if mode == "unique":
        unique = {k for k, r in by_id(source / "peptides.txt").items() if r["Unique (Groups)"] == "yes"}
    samples = sorted({v["Experiment"] for v in evidence.values()})
    excluded = set()
    for e in evidence.values():
        for mod in e["Modifications"].split(","):
            if mod.strip().lstrip("0123456789 ") not in {"Unmodified", "Acetyl (Protein N-term)", "Oxidation (M)"}:
                excluded.add(e["Peptide ID"])
    metrics = Counter(evidence=len(evidence), groups=len(groups), experiments=len(samples), eligible=0,
                      measured=0, zero_signal=0, undefined=0, mismatched=0, intensity_mismatch=0,
                      ge2_or_one_mismatch=0, all_mismatch=0, lowest_ge2_mismatch=0, smallest_mismatch=0,
                      two_then_smallest_mismatch=0, charge_one_only=0, charge_one_mixed=0,
                      mixed_no_two=0, total_not_sum=0, shortcut_mismatch=0, excluded_peptides=len(excluded))
    result, selected, matrix = {}, {}, {}
    for key, row in groups.items():
        if any(row[flag] for flag in helpers["FLAGS"]):
            continue
        metrics["eligible"] += 1
        ids = row["Peptide IDs"].split(";")
        owners = unique if mode == "unique" else {
            p for p, owner in zip(ids, row["Peptide is razor"].split(";"), strict=True) if owner == "True"}
        signal = defaultdict(Counter)
        for link in row["Evidence IDs"].split(";"):
            e = evidence[link]
            if e["Peptide ID"] not in owners or e["Peptide ID"] in excluded:
                continue
            value, charge = float(e["Intensity"] or 0), int(e["Charge"])
            require(math.isfinite(value) and value >= 0 and charge > 0, "Invalid evidence")
            if value:
                signal[e["Experiment"]][charge] += value
                signal["TOTAL"][charge] += value
        count = int(row["iBAQ peptides"])
        for sample in [*samples, "TOTAL"]:
            suffix = "" if sample == "TOTAL" else " " + sample
            released = row["iBAQ" + suffix]
            measured = float(row["Intensity" + suffix])
            s = signal[sample]
            total = math.fsum(s.values())
            positive = sorted(s)
            higher = [q for q in positive if q > 1]
            preferred = (higher or positive or [None])[0]
            chosen = "NA" if not positive else ("ALL" if rule == "all" else str(preferred))
            numerator = total if rule == "all" else s[preferred]
            for q in s:
                selected[key, sample, str(q)] = (s[q], chosen in {"ALL", str(q)})
            metrics["intensity_mismatch"] += not close(total, measured)
            value = None
            if count == 0:
                require(released == "NaN", "Unexpected reported value for zero denominator")
                metrics["undefined"] += 1
                status = "ZERO_COUNT"
            else:
                value = numerator / count
                y = float(released)
                require(math.isfinite(y) and y >= 0, "Unexpected non-finite estimate")
                status = "OK" if positive else "NO_SIGNAL"
                metrics["measured"] += 1
                metrics["zero_signal"] += not positive
                metrics["charge_one_only"] += positive == [1]
                metrics["charge_one_mixed"] += 1 in s and bool(higher)
                metrics["mixed_no_two"] += 1 in s and bool(higher) and 2 not in s
                metrics["mismatched"] += not close(value, y)
                metrics["shortcut_mismatch"] += not close(measured / count, y)
                metrics["all_mismatch"] += not close(total / count, y)
                metrics["ge2_or_one_mismatch"] += not close(s[preferred] / count, y)
                metrics["lowest_ge2_mismatch"] += not close((s[higher[0]] if higher else 0) / count, y)
                low = s[positive[0]] if positive else 0
                metrics["smallest_mismatch"] += not close(low / count, y)
                metrics["two_then_smallest_mismatch"] += not close((s[2] if 2 in s else low) / count, y)
                if sample == "TOTAL":
                    metrics["total_not_sum"] += not close(math.fsum(result[key, t][2] for t in samples) / count, y)
            if sample != "TOTAL":
                matrix[row["Protein IDs"], sample] = value if status == "OK" else None
            result[key, sample] = chosen, total, numerator, count, value, status, released, measured
    return result, selected, matrix, dict(metrics)


def compare_num(text, expected, name):
    if expected is None:
        require(text == "NA", name + " must stay missing")
    else:
        require(math.isclose(float(text), expected, rel_tol=1e-12), name)


def check(args, acc, pin, tmp):
    src = args.source / acc
    cells, charges, matrix, metrics = reconstruct(src, pin)
    require(not metrics["mismatched"] and not metrics["intensity_mismatch"], (acc, metrics))
    require(metrics == pin["expected"], (acc, "Control statistics changed", metrics))
    blind(src / "proteinGroups.txt", tmp / "proteinGroups.txt")
    if "peptides.txt" in pin["files"]:
        blind(src / "peptides.txt", tmp / "peptides.txt")
    for hidden, folder in ((False, src), (True, tmp)):
        dest = tmp / ("hidden" if hidden else "reported")
        cmd = [args.java, "-jar", args.jar, "reporter-quant", "ibaq-evidence", "--input", src / "evidence.txt",
               "--proteins", folder / "proteinGroups.txt", "--out", dest, "--no-config", "--no-log"]
        if "peptides.txt" in pin["files"]:
            cmd.extend(["--peptides", folder / "peptides.txt"])
        if hidden or "mqpar.xml" not in pin["files"]:
            cmd.extend(["--assignment", pin["assignment"], "--charge", pin["charge"]])
        else:
            cmd.extend(["--mqpar", src / "mqpar.xml", "--parameters", src / "parameters.txt"])
        if metrics["undefined"]:
            cmd.extend(["--zero-count", "missing"])
        if not hidden:
            cmd.extend(["--compare", "reported"])
        process = subprocess.run(cmd, capture_output=True, text=True, timeout=420)
        require(process.returncode == 0, f"{acc} {process.stdout} {process.stderr}")
        require((dest / "comparison.tsv").exists() != hidden, "Unexpected comparison file")
        if hidden:
            for name in ("ibaq", "groups", "measurements", "charges", "protein-groups"):
                require(sha(tmp / "reported" / (name + ".tsv")) == sha(dest / (name + ".tsv")),
                        f"{acc} {name} changed with published intensities hidden")
            continue
        info = (dest / "WARNINGS.md").read_text(encoding="utf-8")
        require("DISCREPANCY" not in info and ("ZERO_COUNT" in info) == bool(metrics["undefined"]), "Warnings")
        seen = set()
        for item in rows(dest / "ibaq.tsv"):
            key = item["group_id"], item["sample"]
            require(key in cells and key not in seen, "Duplicate or unknown group/experiment")
            seen.add(key)
            q, total, numerator, count, value, status, _, _ = cells[key]
            require(item["selected_charge"] == q and item["status"] == status, f"{key} charge or status")
            require(int(item["observable_peptides"]) == count, "Peptide count")
            for field, target in (("ibaq", value), ("numerator", numerator), ("sum_intensity", total)):
                compare_num(item[field], target, field)
        require(seen == cells.keys(), "Incomplete groups")
        for item in rows(dest / "comparison.tsv"):
            key = item["group_id"], item["sample"]
            seen.remove(key)
            _, total, _, count, value, _, printed, signal = cells[key]
            require(item["intensity_agrees"] == "true", "Intensity disagreement")
            compare_num(item["sum_intensity"], total, "Summed intensity")
            compare_num(item["reported_intensity"], signal, "Reported intensity")
            compare_num(item["ibaq"], value, "Abundance")
            if count:
                compare_num(item["reported_ibaq"], float(printed), "Published abundance")
                require(item["ibaq_agrees"] == "true", "iBAQ disagreement")
                shortcut = str(close(signal / count, float(printed))).lower()
                require(item["intensity_over_count_agrees"] == shortcut, "Shortcut comparison")
            else:
                require(item["reported_ibaq"] == "NaN" and
                        item["ibaq_agrees"] == item["intensity_over_count_agrees"] == "NA", "Zero denominator")
        require(not seen, "Missing comparison rows")
        for item in rows(dest / "charges.tsv"):
            amount, selected = charges.pop((item["group_id"], item["sample"], item["charge"]))
            compare_num(item["intensity"], amount, "Charge intensity")
            require(item["selected"] == str(selected).lower(), "Charge selection")
        require(not charges, "Incomplete charge table")
        for item in rows(dest / "protein-groups.tsv"):
            protein = item.pop("Protein IDs")
            for sample, text in item.items():
                compare_num(text, matrix.pop((protein, sample)), "Analysis matrix")
        require(not matrix, "Incomplete analysis matrix")
    return dict(version=pin["version"], assignment=pin["assignment"], charge=pin["charge"],
                settings_checked="mqpar.xml" in pin["files"], blind_identical=True, **metrics)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "jar", "java", "report"):
        parser.add_argument("--" + name, required=True, type=Path)
    parser.add_argument("--fetch", action="store_true", help="Download missing pinned public exports only")
    args = parser.parse_args()
    require(not args.report.exists(), "Use a new report path")
    pins = json.loads(PINS.read_text(encoding="utf-8"))
    require(set(pins) == {"PXD047765", "PXD058540", "PXD053008", "PXD087375", "PXD077204"}, "Incomplete sources")
    verify_inputs(args.source, pins, args.fetch)
    result = dict(jar_sha256=sha(args.jar), inputs_sha256=sha(PINS), studies={}, maxquant_execution="SKIPPED")
    for acc, pin in pins.items():
        with tempfile.TemporaryDirectory(prefix="charge-") as tmp:
            result["studies"][acc] = check(args, acc, pin, Path(tmp))
        print(acc, result["studies"][acc]["measured"], "numeric iBAQ comparisons", flush=True)
    verify_inputs(args.source, pins, False)
    require(sha(args.jar) == result["jar_sha256"] and sha(PINS) == result["inputs_sha256"], "Inputs changed")
    result["status"] = "PASS"
    with args.report.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")


if __name__ == "__main__":
    main()
