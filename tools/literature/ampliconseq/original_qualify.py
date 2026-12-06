"""Qualify the three released caller selections on complete and bounded Cambridge cell-line cohorts."""
import argparse
import csv
import json
from pathlib import Path

from original_compare import binary_hash, compare


def check_case(direct, product, dataset, expected, caller):
    status = json.loads((direct / "exit.json").read_text())
    actual = json.loads((product / "analysis-status.json").read_text())
    result = {
        "caller": caller,
        "dataset": dataset,
        "direct_exit": status["exit"],
        "packaged_exit": actual["exit_code"],
        **expected,
    }
    if status["caller"] != caller or status["minimumAlleleFraction"] != .01:
        raise ValueError("Unexpected caller or detection threshold in original invocation")
    if status["exit"] or actual["exit_code"]:
        result["status"] = "NO_RESULT"
        return result
    info = json.loads((product / "original-result.json").read_text())
    r = compare(direct, product, product / "trace.tsv")
    warning = (product / "WARNINGS.md").read_text()
    amplicons=set();coordinates=set();positive=set();library_ids=set()
    with (direct/"published/pileup_counts.txt").open(newline="") as stream:
        for row in csv.DictReader(stream,delimiter="\t"):
            key=(row["Chromosome"],int(row["Position"]))
            coordinates.add(key);amplicons.add(row["Amplicon"]);library_ids.add(row["ID"])
            if int(row["Depth"])>0:positive.add(key)
    result.update(r, packaged_libraries=info["libraries"], variant_summary_rows=info["variant_rows"],
                  pileup_rows=info["pileup_rows"], observed_pileup_libraries=len(library_ids),
                  observed_pileup_amplicons=len(amplicons), distinct_pileup_positions=len(coordinates),
                  positive_depth_positions=len(positive), vep_disabled_warning="VEP annotation was disabled" in warning)
    required = [r["task_name_multiplicities_equal"], r["all_table_rows_equal"],
                r["all_vcf_records_equal"], r["all_vcf_declaration_headers_equal"],
                not r["figure_mismatches"], r["qc_report"].get("html_structure_equal"),
                info["status"] == "PASS", r["vcf_files"] == expected["libraries"],
                result["vep_disabled_warning"]]
    result["status"] = "PASS" if all(required) else "DISCREPANCY"
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("jar", "alignment-metrics", "vardict-direct", "vardict-product",
                "haplotypecaller-direct", "haplotypecaller-product", "mutect2-direct",
                "mutect2-product", "receipt"):
        p.add_argument("--" + key, required=True, type=Path)
    p.add_argument("--scheduler-launcher", type=Path)
    a = p.parse_args()
    if a.receipt.exists():
        raise FileExistsError(a.receipt)
    alignment = json.loads(a.alignment_metrics.read_text())
    assert alignment["libraries"] == 12 and alignment["reference_contigs"] == 86
    complete = {"libraries": 12, "amplicons": 377, "source_input_reads_complete": True}
    subset = {"libraries": 4, "amplicons": 8, "paired_templates_per_library": 50000,
              "source_input_reads_complete": False}
    cases = {}
    for caller, scope, attrs in [
        ("VarDict", "all 12 complete 10-ng libraries from four author dilution groups", complete),
        ("HaplotypeCaller", "four first-50000-pair aliquots, first eight source panel targets", subset),
        ("Mutect2", "four first-50000-pair aliquots, first eight source panel targets", subset),
    ]:
        key = caller.lower()
        cases[key] = check_case(getattr(a, key + "_direct"), getattr(a, key + "_product"),
                                scope, attrs, caller)
    result = {"status": "PASS" if all(r["status"] == "PASS" for r in cases.values()) else "REVIEW",
              "jar_sha256": binary_hash(a.jar), "release": "1.0",
              "commit": "48e81e68c12eac2e161b5fda80a6fbfed77eb709",
              "human_input": "External NGTAS Cambridge cell-line benchmark, Figshare 7387370 version 3",
              "alignment": alignment, "cases": cases,
              "reference_build": "GRCh37 hs37d5", "minimum_allele_fraction": .01,
              "vep_annotation": False,
              "scope": "Independent software comparison. The external human control has no published ampliconseq calls as a truth set."}
    if a.scheduler_launcher:
        for dest in (a.vardict_direct, a.vardict_product):
            if "cpus=12; memory=64 GB;" not in (dest / "nextflow.log").read_text():
                raise ValueError("The complete cohort's direct and packaged scheduler allocations must match")
        launcher=a.scheduler_launcher.absolute()
        key=binary_hash(launcher)
        inputs=json.loads((a.vardict_product / "input-sha256.json").read_text())
        if inputs.get(str(launcher)) != key:
            raise ValueError("Packaged workflow did not record the benchmark launcher used")
        result["full_cohort_scheduler"]={"nextflow":"25.10.0",
                 "nextflow_dist_sha256":"294376ec555695ee0b92e21477600f97c113f2d1ed3fb1f480daf2ee439c4626",
                 "launcher":"tools/literature/ampliconseq/original_capacity.py",
                 "launcher_sha256":key,"direct_and_packaged_cpus":12,
                 "direct_and_packaged_memory_GB":64,"scientific_arguments_unchanged":True}
    a.receipt.write_text(json.dumps(result, indent=2) + "\n")
    if result["status"] != "PASS":
        raise SystemExit(2)


if __name__ == "__main__":
    main()
