#!/usr/bin/env python3
"""Exercise the actual packaged native audit on all complete original controls."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", required=True)
    parser.add_argument("--jar", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    root = Path(args.out).absolute()
    root.mkdir()
    pairs = []
    references = []
    profiles = set()
    for completed in sorted(Path(args.controls).rglob("COMPLETED.json")):
        record = json.loads(completed.read_text())
        if record.get("status") != "ORIGINAL_BISMARK_WHOLE_PUBLIC_CONTROLS_COMPLETE":
            continue
        profile = record["bismark"] + "/" + record["aligner"]
        if profile in profiles:
            raise ValueError("Duplicate original profile")
        profiles.add(profile)
        references.append(completed.parent / record["reference"])
        for output in record["outputs"]:
            pairs.append({"id": profile.replace("/", "-") + "-" + output["control"], "bismark_release_tag": record["bismark"],
                          "coverage": str((completed.parent / output["coverage"]).resolve()),
                          "genome_wide": str((completed.parent / output["cytosines"]).resolve())})
    expected = {"0.16.2/bowtie2-2.4.1", "0.20.0/bowtie2-2.3.0", "0.20.1/bowtie2-2.3.0",
                "0.20.0/bowtie-1.3.1", "0.20.1/bowtie-1.3.1"}
    if profiles != expected or len(pairs) != 15:
        raise ValueError("Require all five original profiles and all 15 whole controls")
    reference = references[0]
    if len({hashlib.sha256(path.read_bytes()).hexdigest() for path in references}) != 1:
        raise ValueError("Original complete public references differ")
    request = {"schema_version": 2, "reference": {"fasta": str(reference.resolve()),
               "fai": str(Path(str(reference) + ".fai").resolve())},
               "coordinates": {"coverage": "ONE_BASED", "genome_wide": "ONE_BASED"},
               "contexts": "ALL_CX", "limits": {"report_pairs": 15, "records_per_report": 10000000,
               "file_bytes": 100000000, "total_input_bytes": 2000000000, "contig_bases": 10000000},
               "report_pairs": pairs}
    request_path = root / "request.json"
    request_path.write_text(json.dumps(request, indent=2) + "\n")
    base = ["java", "-Xmx512m", "-cp", str(Path(args.jar).resolve()), "org.jlinalg.cli.BismarkToolsCli"]

    def run(name, argv, expected_code):
        with (root / (name + ".stdout")).open("xb") as stdout, (root / (name + ".stderr")).open("xb") as stderr:
            result = subprocess.run(base + argv, stdout=stdout, stderr=stderr, timeout=300, check=False)
        if result.returncode != expected_code:
            raise ValueError("Packaged " + name + " returned " + str(result.returncode) + "; inspect logs")

    run("whole-cohort", ["--audit-request", str(request_path), "--out", str(root / "positive")], 0)
    completed = json.loads((root / "positive/COMPLETED.json").read_text())
    if completed["report_pairs"] != 15 or completed["upstream_execution_performed"]:
        raise ValueError("Packaged native audit scope differs")
    # Deliberate negative derivative only. Preserve every original source output.
    with gzip.open(pairs[-1]["genome_wide"], "rt", encoding="utf-8") as stream:
        rows = stream.readlines()
    if len(rows) < 2:
        raise ValueError("Whole original genome-wide control is unexpectedly empty")
    negative = root / "deliberately-missing-last-reference-site.txt"
    negative.write_text("".join(rows[:-1]))
    bad = json.loads(json.dumps(request))
    bad["report_pairs"][-1]["genome_wide"] = str(negative)
    bad_path = root / "negative-request.json"
    bad_path.write_text(json.dumps(bad, indent=2) + "\n")
    run("incomplete-last-pair", ["--audit-request", str(bad_path), "--out", str(root / "negative")], 2)
    if (root / "negative/COMPLETED.json").exists() or not (root / "negative/FAILURE.json").is_file():
        raise ValueError("Incomplete final report pair admitted a completed cohort")
    run("export-setup", ["--export-setup", str(root / "exported-setup")], 0)
    export = json.loads((root / "exported-setup/EXPORT.json").read_text())
    if export["analysis_performed"] or export["installation_performed"]:
        raise ValueError("Separate setup export performed analysis or installation")
    (root / "COMPLETED.json").write_text(json.dumps({"status": "PACKAGED_NATIVE_BISMARK_ALL_ORIGINAL_REPORTS_PASS",
        "original_profiles": sorted(profiles), "whole_report_pairs": 15, "last_pair_prefix_refused": True,
        "upstream_mapping_adapter_qualified": False, "YAP_two_pass_qualified": False}, indent=2) + "\n")
    print("Packaged native audit: all 15 original whole reports passed; incomplete last pair rejected")


if __name__ == "__main__":
    main()
