# SPDX-License-Identifier: GPL-3.0-or-later
"""Recalculate released group and experiment iBAQ from pinned local evidence. No search or downloads."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
import shutil
from pathlib import Path
import subprocess
import tempfile
import xml.etree.ElementTree as ET

PINS = Path(__file__).with_name("measurements.json")
FLAGS = ("Reverse", "Potential contaminant", "Only identified by site")
UNIQUE = "PXD047765"


def require(condition, detail):
    if not condition:
        raise ValueError(detail)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)


def by_id(path):
    result = {}
    for row in rows(path):
        key = row["id"]
        require(key and key not in result, f"Blank or duplicate id in {path.name}")
        result[key] = row
    return result


def select(signal, unique):
    if not signal:
        return "NA", 0
    if unique:
        charge = min((q for q in signal if q >= 2), default=None)
        return (str(charge), signal[charge]) if charge else ("NA", 0)
    return "ALL", math.fsum(signal.values())


def oracle(source, unique):
    evidence = by_id(source / "evidence.txt")
    groups = by_id(source / "proteinGroups.txt")
    samples = sorted({r["Experiment"] for r in evidence.values()})
    require("" not in samples and "TOTAL" not in samples, "Invalid experiment")
    metrics = Counter(raw=len(groups), evidence=len(evidence), experiments=len(samples), excluded=0,
                      cells=0, zero=0, no_eligible_charge=0, intensity_mismatch=0, ibaq_mismatch=0,
                      intensity_over_count_mismatch=0)
    if unique:
        metrics.update(positive_only_exclusion_mismatch=0, all_charge_mismatch=0)
        unique_ids = {k for k, r in by_id(source / "peptides.txt").items() if r["Unique (Groups)"] == "yes"}
        # The scope here is the entire peptide, including observations with no intensity.
        affected = [r for r in evidence.values() if any(m in r["Modifications"]
                                                       for m in ("Deamidation (NQ)", "Phospho (STY)"))]
        excluded = {r["Peptide ID"] for r in affected}
        positive = {r["Peptide ID"] for r in affected if float(r["Intensity"] or 0) > 0}
        metrics.update(disallowed_peptides=len(excluded), disallowed_blank_only=len(excluded - positive))

    metrics.update(total_not_sum=0, positive=0)
    if not unique:
        metrics.update(incorrect_charge_selection_mismatch=0, singly_charged_only=0)
    result = {}
    for key, group in groups.items():
        if any(group[f] for f in FLAGS):
            metrics["excluded"] += 1
            continue
        peptides = group["Peptide IDs"].split(";")
        if unique:
            eligible = unique_ids.intersection(peptides) - excluded
            alternative = unique_ids.intersection(peptides) - positive
        else:
            flags = group["Peptide is razor"].split(";")
            eligible = {p for p, flag in zip(peptides, flags, strict=True) if flag == "True"}
        signals, baseline = defaultdict(Counter), defaultdict(Counter)
        for link in group["Evidence IDs"].split(";"):
            row = evidence[link]
            if not row["Intensity"]:
                continue
            pid, q, value = row["Peptide ID"], int(row["Charge"]), float(row["Intensity"])
            require(pid in peptides and math.isfinite(value) and value > 0 and q > 0, "Invalid linked evidence")
            for sample in (row["Experiment"], "TOTAL"):
                if pid in eligible:
                    signals[sample][q] += value
                if unique and pid in alternative:
                    baseline[sample][q] += value

        count = int(group["iBAQ peptides"])
        for sample in [*samples, "TOTAL"]:
            suffix = "" if sample == "TOTAL" else " " + sample
            measured = float(group["Intensity" + suffix])
            released = float(group["iBAQ" + suffix])
            signal = signals[sample]
            total = math.fsum(signal.values())
            charge, numerator = select(signal, unique)
            expected = numerator / count
            result[key, sample] = charge, total, numerator, count, expected
            metrics["cells"] += 1
            metrics["zero"] += expected == 0
            metrics["positive"] += expected > 0
            if sample == "TOTAL":
                pooled = math.fsum(result[key, s][2] for s in samples)
                metrics["total_not_sum"] += not math.isclose(pooled / count, released, rel_tol=1e-4)
            if not unique:
                metrics["singly_charged_only"] += set(signal) == {1}
                filtered = select(signal, True)[1]
                metrics["incorrect_charge_selection_mismatch"] += not math.isclose(filtered / count, released, rel_tol=1e-4)
            metrics["no_eligible_charge"] += total > 0 and charge == "NA"
            metrics["intensity_mismatch"] += not math.isclose(total, measured, rel_tol=1e-4)
            metrics["ibaq_mismatch"] += not math.isclose(expected, released, rel_tol=1e-4)
            metrics["intensity_over_count_mismatch"] += not math.isclose(measured / count, released, rel_tol=1e-4)
            if unique:
                alt = select(baseline[sample], True)[1]
                metrics["positive_only_exclusion_mismatch"] += not math.isclose(alt / count, released, rel_tol=1e-4)
                metrics["all_charge_mismatch"] += not math.isclose(total / count, released, rel_tol=1e-4)
    metrics["groups"] = len(groups) - metrics["excluded"]
    return result, dict(metrics)


def blind(path, target):
    with path.open(encoding="utf-8-sig", newline="") as inp, target.open("x", encoding="utf-8", newline="") as out:
        reader = csv.reader(inp, delimiter="\t", quoting=csv.QUOTE_NONE)
        writer = csv.writer(out, delimiter="\t", quoting=csv.QUOTE_NONE, lineterminator="\n")
        header = next(reader)
        writer.writerow(header)
        hide = [i for i, name in enumerate(header) if name != "iBAQ peptides"
                and ("intensity" in name.lower() or "ibaq" in name.lower())]
        require(hide, "No published signal fields found")
        for row in reader:
            for index in hide:
                row[index] = ""
            writer.writerow(row)


def check(args, acc, pin, tmp):
    source, unique = args.source / acc, acc == UNIQUE
    required = {"proteinGroups.txt", "evidence.txt", "parameters.txt"}
    if unique:
        required.add("peptides.txt")
    require(required.issubset(pin["files"]), "Incomplete measurement pin")
    for name, expected in pin["files"].items():
        path = source / name
        require(path.stat().st_size == expected["bytes"] and sha(path) == expected["sha256"], name)
    params = (source / "parameters.txt").read_text(encoding="utf-8-sig").splitlines()
    mode = "unique" if unique else "razor"
    require("Version\t" + pin["version"] in params and "iBAQ\tTrue" in params and
            "Peptides used for protein quantification\t" + mode.title() in params, acc)
    require("Use only unmodified peptides and\tTrue" in params
            and "Discard unmodified counterpart peptides\tTrue" in params
            and "Modifications included in protein quantification\tOxidation (M);Acetyl (Protein N-term)" in params, acc)
    if unique:
        settings = ET.parse(source / "mqpar.xml")
        require(settings.findtext(".//ibaqChargeNormalization") == "True", "Check charge setting")
    oracle_cells, metrics = oracle(source, unique)
    require(not metrics["intensity_mismatch"] and not metrics["ibaq_mismatch"], (acc, metrics))
    require((metrics["cells"], metrics["zero"]) == ((11893, 2444) if unique else (1662, 252)), acc)
    if unique:
        require((metrics["positive_only_exclusion_mismatch"], metrics["all_charge_mismatch"],
                 metrics["intensity_over_count_mismatch"]) == (22, 5950, 5950), "Unexpected baselines")

        require((metrics["total_not_sum"], metrics["disallowed_peptides"],
                 metrics["disallowed_blank_only"]) == (302, 139, 19), "Counterpart or pooling rule")
    else:
        require((metrics["incorrect_charge_selection_mismatch"], metrics["singly_charged_only"]) == (716, 2), "Incorrect charge baseline")

    for name in required - {"parameters.txt", "evidence.txt"}:
        blind(source / name, tmp / name)
    shutil.copyfile(source / "evidence.txt", tmp / "evidence.txt")
    for directory, output, extra in ((source, tmp / "original", ["--compare", "reported"]), (tmp, tmp / "blind", [])):
        peptide = ["--peptides", directory / "peptides.txt"] if unique else []
        subprocess.run([args.java, "-jar", args.jar, "reporter-quant", "ibaq-evidence",
                        "--input", directory / "evidence.txt", "--proteins", directory / "proteinGroups.txt",
                        "--assignment", mode, *peptide, "--charge", "lowest-ge2" if unique else "all",
                        *extra, "--out", output, "--no-config", "--no-log"], check=True, timeout=240)
        seen = set()
        for row in rows(output / "ibaq.tsv"):
            key = row["group_id"], row["sample"]
            require(key in oracle_cells and key not in seen, f"{acc} unexpected or duplicate group/sample")
            seen.add(key)
            charge, total, numerator, count, value = oracle_cells[key]
            require(row["selected_charge"] == charge and int(row["observable_peptides"]) == count,
                    f"{acc} charge or peptide count")
            for field, target in (("sum_intensity", total), ("numerator", numerator), ("ibaq", value)):
                require(math.isclose(float(row[field]), target, rel_tol=1e-12), f"{acc} {field}")
        require(len(seen) == len(oracle_cells), f"{acc} omitted cells")
        check_file = output / "comparison.tsv"
        require(check_file.is_file() == bool(extra), "Unexpected comparison state")
        if extra:
            audit = list(rows(check_file))
            require(len(audit) == len(seen) and {(r["group_id"], r["sample"]) for r in audit} == seen,
                    "Unexpected comparison cells")
            require(all(r["intensity_agrees"] == r["ibaq_agrees"] == "true" for r in audit),
                    "Comparison disagrees with independent reconstruction")
            require(sum(r["intensity_over_count_agrees"] == "false" for r in audit)
                    == metrics["intensity_over_count_mismatch"], "Reported baseline changed")
    for name in ("ibaq.tsv", "protein-groups.tsv", "groups.tsv", "measurements.tsv", "charges.tsv"):
        require(sha(tmp / "original" / name) == sha(tmp / "blind" / name), "Blinding changed " + name)
    return dict(version=pin["version"], blind_identical=True, **metrics)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("source", "java", "jar", "report"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    require(not args.report.exists(), "Supply a new report path")
    pins = json.loads(PINS.read_text(encoding="utf-8"))
    require(set(pins) == {UNIQUE, "PXD058540"}, "Missing or unexpected accession")
    report = dict(jar_sha256=sha(args.jar), sources_sha256=sha(PINS), studies={},
                  scope="Reconstruction from published evidence and supplied peptide counts. No MaxQuant run.")
    for acc, pin in pins.items():
        with tempfile.TemporaryDirectory(prefix="ibaq-evidence-") as folder:
            report["studies"][acc] = check(args, acc, pin, Path(folder))
    require(sha(args.jar) == report["jar_sha256"] and sha(PINS) == report["sources_sha256"], "Inputs changed")
    report["status"] = "PASS"
    with args.report.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
    print("PASS", {acc: study["cells"] for acc, study in report["studies"].items()})


if __name__ == "__main__":
    main()
