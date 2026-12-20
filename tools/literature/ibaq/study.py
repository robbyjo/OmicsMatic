# SPDX-License-Identifier: GPL-3.0-or-later
"""Compare a local jar to two pinned human proteinGroups exports. No network or external search."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import tempfile

ID = "Protein IDs"
FLAGS = ("Reverse", "Potential contaminant", "Only identified by site")
PINS = Path(__file__).with_name("sources.json")
EXPECTED = {
    # rows, eligible, multi-ID, intensity pairs, both zero, outside tolerance
    "PXD058540": (593, 554, 55, 1662, 252, 0),
    "PXD047765": (1796, 1699, 170, 11893, 2444, 5950),
}


def require(condition, description):
    if not condition:
        raise ValueError(description)


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check(args, acc, pin, tmp):
    source = args.source / acc
    for name, expected in pin["files"].items():
        path = source / name
        require(path.stat().st_size == expected["bytes"] and sha(path) == expected["sha256"], name)
    params = (source / "parameters.txt").read_text(encoding="utf-8-sig").splitlines()
    require("Version\t" + pin["version"] in params and "iBAQ\tTrue" in params
            and "Min. peptide Length\t7" in params
            and any(p.startswith("Fasta file\t") and p.endswith("\\" + pin["fasta"]) for p in params), acc)
    raw = rows(source / "proteinGroups.txt")
    selected = [row for row in raw if not any(row[f] for f in FLAGS)]
    by_id = {row[ID]: row for row in selected}
    require(len(by_id) == len(selected), "duplicate group")
    channels = {k: "iBAQ" + k[len("Intensity"):] for k in raw[0]
                if k == "Intensity" or k.startswith("Intensity ")}
    groups, signals, out = tmp / "groups.tsv", tmp / "signals.tsv", tmp / "quant"
    with groups.open("w", encoding="utf-8", newline="") as g, signals.open("w", encoding="utf-8", newline="") as s:
        group, data = csv.writer(g, delimiter="\t"), csv.writer(s, delimiter="\t")
        group.writerow([ID])
        data.writerow(["protein_id", "sample", "measurement", "intensity"])
        for key, row in by_id.items():
            # No reported peptide count or iBAQ value is provided to Java.
            group.writerow([key])
            for channel in channels:
                data.writerow([key, channel, row["id"], row[channel]])
    subprocess.run([args.java, "-jar", args.jar, "reporter-quant", "ibaq", "--input", signals,
                    "--proteins", groups, "--fasta", source / pin["fasta"], "--group-policy", "leading",
                    "--enzyme", "trypsin-p", "--min-length", "7", "--out", out, "--no-config", "--no-log"],
                   check=True, timeout=240)
    audit = rows(out / "denominator-audit.tsv")
    require([r[ID] for r in audit] == list(by_id), "groups or order changed")
    multi = 0
    for item in audit:
        key = item[ID]
        multi += int(";" in key)
        require(item["leading_id"] == key.split(";")[0] and item["length"] == by_id[key]["Sequence length"]
                and item["observable_peptides"] == by_id[key]["iBAQ peptides"], key)
    metrics = {k: dict(zero=0, positive_agree=0, disagree=0, one_zero=0) for k in channels}
    seen, examples = set(), []
    for item in rows(out / "ibaq.tsv"):
        key, channel = item["protein_id"], item["sample"]
        require((key, channel) not in seen, "duplicate cell")
        seen.add((key, channel))
        row = by_id[key]
        x, y = float(row[channel]), float(row[channels[channel]])
        n, estimate = int(row["iBAQ peptides"]), float(item["ibaq"])
        require(math.isfinite(x) and math.isfinite(y) and min(x, y) >= 0 and estimate == x / n, key)
        values = metrics[channel]
        if estimate == y == 0:
            values["zero"] += 1
        elif abs(estimate - y) <= 1e-4 * max(estimate, y):
            values["positive_agree"] += 1
        else:
            values["disagree"] += 1
            values["one_zero"] += int(min(estimate, y) == 0)
            if len(examples) < 5:
                examples.append(dict(group=key, channel=channel, intensity=x, count=n,
                                     calculated=estimate, reported=y))
    require(len(seen) == len(by_id) * len(channels), "missing cells")
    zero = sum(m["zero"] for m in metrics.values())
    different = sum(m["disagree"] for m in metrics.values())
    observed = len(raw), len(audit), multi, len(seen), zero, different
    require(observed == EXPECTED[acc], (acc, observed))
    return dict(version=pin["version"], raw=len(raw), excluded=len(raw)-len(audit),
                denominators_matched=len(audit), multi_id=multi, single_id=len(audit)-multi,
                cells=len(seen), both_zero=zero, within_tolerance_positive=len(seen)-different-zero,
                outside_tolerance=different, channels=metrics, differences=examples)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("source", "java", "jar", "out"):
        parser.add_argument("--" + flag, type=Path, required=True)
    args = parser.parse_args()
    report = dict(jar_sha256=sha(args.jar), sources_sha256=sha(PINS), studies={},
                  warning="Count agreement only. PXD047765 has abundance differences. No licensed execution.")
    for acc, pin in json.loads(PINS.read_text(encoding="utf-8")).items():
        with tempfile.TemporaryDirectory(prefix="ibaq-") as folder:
            report["studies"][acc] = check(args, acc, pin, Path(folder))
    require(set(report["studies"]) == set(EXPECTED), "missing study")
    require(report["jar_sha256"] == sha(args.jar), "package changed")
    with args.out.open("x", encoding="utf-8") as handle:
        json.dump(report, handle, indent=2)
        handle.write("\n")
    print(report["warning"])


if __name__ == "__main__":
    main()
