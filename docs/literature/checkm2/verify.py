# SPDX-License-Identifier: GPL-3.0-or-later
"""Independently audit the P054 CheckM2 comparison and Java report import."""
import argparse
import csv
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
FIELDS = ["Genome_Size", "Total_Contigs", "Contig_N50", "Max_Contig_Length"]
OUTPUTS = ["quality.tsv", "summary.tsv", "comparison.tsv", "reference-summary.tsv"]


def require(ok, text):
    if not ok:
        raise ValueError(text)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    return h.hexdigest()


def records(path, key="Name"):
    with path.open(encoding="utf8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    indexed = {r[key]: r for r in rows}
    require(len(rows) == len(indexed) > 0, f"Duplicate or missing keys in {path}")
    return indexed


def summary(path):
    return {k: int(r["value"]) for k, r in records(path, "metric").items()}


def stats(fasta):
    lengths = sorted(sum(len(t) for t in part.splitlines()[1:])
                     for part in fasta.read_bytes().split(b">")[1:])
    total = sum(lengths)

    def at(index):
        for length in lengths:
            if index < length:
                return length
            index -= length
        raise ValueError("Invalid FASTA lengths")

    return [total, len(lengths), (at((total - 1) // 2) + at(total // 2)) // 2, lengths[-1]]


def scores(row, suffix=""):
    return [Decimal(row[name + suffix]) for name in ("Completeness", "Contamination")]


def passed(values):
    return values[0] > 90 and values[1] < 5


def verified(folder):
    status = json.loads((folder / "analysis-status.json").read_text())
    require(status == {"status": "completed", "exit_code": 0}, f"Inspect {folder}/WARNINGS.md")


def compare(args):
    src = json.loads((HERE / "sources.json").read_text())
    require(sha(args.study) == src["comparison"]["sha256"], "Wrong study table")
    refs = records(args.study, "bin")
    require(len(refs) == 19253, "Expected all published rows")
    direct = records(args.direct)
    require(len(direct) == 5 and direct.keys() == src["assemblies"].keys(), "Input set mismatch")
    args.scratch.mkdir()
    mapping = args.scratch / "mapping.tsv"
    with mapping.open("x", encoding="utf8", newline="") as f:
        f.write("Name\tbin\n")
        for key, info in sorted(src["assemblies"].items()):
            f.write(key + "\t" + info["bin"] + "\n")
    imported = args.scratch / "import"
    subprocess.run([args.java, "-jar", args.jar, "checkm2", "report", "--input", args.direct,
                    "--reference", args.study, "--mapping", mapping, "--out", imported,
                    "--no-config", "--no-log"], check=True)
    verified(imported)
    quality = records(imported / "quality.tsv")
    comparison = records(imported / "comparison.tsv")
    require(list(quality) == list(comparison) == list(direct), "Import changed row identity or order")
    expected = dict(reference_bins=len(refs),
                    reference_strict_pair=sum(passed(scores(p, "_CheckM2")) for p in refs.values()),
                    matched_bins=len(direct), same_scores=0, same_assembly_statistics=0, changed_strict_pair=0)
    totals = dict(bins=len(direct), strict_pair=0, low_confidence=0, general_model=0, specific_model=0)
    results = {}
    for key, raw in direct.items():
        info = src["assemblies"][key]
        fasta = args.assemblies / (key + ".fna")
        require(sha(fasta) == info["fasta_sha256"], f"Changed assembly for {key}")
        lengths = stats(fasta)
        require(lengths == [int(raw[k]) for k in FIELDS], f"Unexpected assembly statistics for {key}")
        study = refs[info["bin"]]
        current, published = scores(raw), scores(study, "_CheckM2")
        match = lengths == [int(study[k]) for k in FIELDS]
        observed = passed(current)
        previous = passed(published)
        totals["strict_pair"] += observed
        totals["low_confidence"] += raw["Additional_Notes"] != "None"
        totals["general_model" if raw["Completeness_Model_Used"].startswith("Gradient") else "specific_model"] += 1
        expected["same_scores"] += current == published
        expected["same_assembly_statistics"] += match
        expected["changed_strict_pair"] += observed != previous
        require(quality[key] == {**raw, "strict_pair": str(observed).lower()}, f"Changed original fields for {key}")
        diff = comparison[key]
        require(diff["bin"] == info["bin"], "Wrong bin")
        for field, a, b in zip(("completeness", "contamination"), current, published):
            require([Decimal(diff[p + field]) for p in ("observed_", "published_", "delta_")] ==
                    [a, b, a - b], f"Wrong {field} comparison for {key}")
        flags = {"observed_strict_pair": observed, "published_strict_pair": previous,
                 "assembly_statistics_match": match}
        require(all(diff[k] == str(v).lower() for k, v in flags.items()), f"Wrong status for {key}")
        results[key] = {"report": raw, "comparison": diff}
    require(summary(imported / "summary.tsv") == totals, "Incorrect report totals")
    require(summary(imported / "reference-summary.tsv") == expected, "Incorrect comparison totals")
    result = dict(status="verified", jar_sha256=sha(args.jar), verifier_sha256=sha(Path(__file__)),
                  installer_sha256=sha(HERE / "install.py"), sources_sha256=sha(HERE / "sources.json"),
                  direct_sha256=sha(args.direct), reference_sha256=sha(args.study), mapping_sha256=sha(mapping),
                  import_sha256={t: sha(imported / t) for t in OUTPUTS}, totals=totals,
                  reference=expected, results=results, compared_run=False)
    if args.run:
        verified(args.run)
        raw = args.run / "quality_report.tsv"
        require(records(raw) == direct, "Original CheckM2 report fields differ")
        for table in OUTPUTS:
            key = "metric" if table.endswith("summary.tsv") else "Name"
            require(records(args.run / table, key) == records(imported / table, key), f"Run differs in {table}")
        result.update(compared_run=True, run_sha256=sha(raw),
                      run_tables_sha256={t: sha(args.run / t) for t in OUTPUTS})
    print("Compared with published scores", expected)
    with args.out.open("x", encoding="utf8") as f:
        json.dump(result, f, indent=2)
        f.write("\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("jar", "study", "direct", "assemblies", "out", "scratch"):
        parser.add_argument("--" + option, required=True, type=Path)
    parser.add_argument("--run", type=Path, help="Also compare a complete checkm2 run directory")
    parser.add_argument("--java", default="java")
    try:
        compare(parser.parse_args())
    except FileNotFoundError as exc:
        parser.exit(3, f"SKIP3. Supply all requested files and Java. {exc}\n")
    except (OSError, ArithmeticError, KeyError, ValueError, subprocess.SubprocessError) as exc:
        parser.exit(2, f"FAIL2. {exc}. Check the reports, logs and output paths.\n")
