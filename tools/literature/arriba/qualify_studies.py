"""Rebuild an Arriba qualification receipt from the original caller and study comparisons."""
import argparse
import hashlib
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[3]
DIRECTORY = ROOT / "docs/literature/arriba"
TABLES = ("fusions.tsv", "fusions.discarded.tsv")
STUDIES = {"SUDHL6": ("SRR19938568", 66_359_172, "PVT1"), "RCK8": ("SRR19938574", 62_974_140, "CD274")}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require_sha(value, message):
    require(isinstance(value, str) and re.fullmatch(r"[a-f0-9]{64}", value), message)


def ck397(study, support, figures_hash, archive, runtime, jar):
    require((study["paper"], study["sample"], study["accession"]) == ("P082", "CK397", "ERR13632337") and
            study["publication"] == "https://doi.org/10.1038/s41588-024-01999-x", "Wrong AML sample or article")
    require(study["original_and_packaged_byte_equal"] and set(study["results"]) == set(TABLES),
            "Both complete original and packaged CK397 tables must agree")
    require(study["figure_receipt_sha256"] == support["figure_receipt_sha256"] == figures_hash and
            study["expected_junction"] == support["positions_grch38"] == ["3:128618384", "3:169477794"],
            "CK397 figure coordinates or source changed")
    require(study["sra_sha256"] == archive["sha256"] and archive["full_generation_readback_verified"] and
            int(study["alignment_statistics"]["Number of input reads"]) == support["read_pairs"] == 54_739_358,
            "CK397 alignment or raw library is incomplete")
    require(len(study["input_sha256"]) == 2 and len(study["reference_sha256"]) >= 4, "Missing CK397 input identities")
    require({runtime["arriba_sha256"], runtime["star_sha256"], jar} == set(study["binaries_sha256"].values()),
            "CK397 source binaries differ")
    for value in [*study["input_sha256"].values(), *study["reference_sha256"].values()]:
        require_sha(value, "Invalid CK397 input checksum")
    raw = {r["minimum_bases_each_side"]: r["distinct_input_templates"] for r in support["counts"]}
    require(raw == {12: 17, 20: 9, 30: 4}, "Independent matching templates changed")
    tables = {}
    for name in TABLES:
        data = study["results"][name]
        require_sha(data["sha256"], "Invalid CK397 table checksum")
        hits = data["exact_coordinate_pair_matches"]
        require(data["rows"] >= len(hits), "Invalid CK397 table dimensions")
        tables[name] = dict(rows=data["rows"], exact_printed_coordinate_rows=len(hits),
                            exact_oriented_both_arm_rows=sum(bool(r["caller_5prime_figure_arm_matches"] and
                                                                 r["caller_3prime_figure_arm_matches"]) for r in hits),
                            other_rows_within_100bp=len(data["other_calls_within_100bp_of_both_ends"]),
                            sha256=data["sha256"])
    state = ("same coordinate pair among passing calls" if tables[TABLES[0]]["exact_printed_coordinate_rows"] else
             "same coordinate pair only among discarded calls" if tables[TABLES[1]]["exact_printed_coordinate_rows"] else
             "coordinate pair absent from both reports under the selected settings")
    require(study["comparison"] == state, "CK397 interpretation does not reflect the passing and discarded tables")
    return dict(edition="1.2.0", completed_pairs=support["read_pairs"], comparison=state, tables=tables,
                independent_exact_templates_by_minimum_arm={str(k): v for k,v in raw.items()})


def lymphoma(study, archives, runtime, jar):
    require(study["paper"] == "P089" and study["doi"] == "10.1038/s41588-023-01561-1" and
            set(study["results"]) == set(STUDIES), "Incomplete P089 cell-line population")
    results = {}
    for cell, (accession, pairs, partner) in STUDIES.items():
        case = study["results"][cell]
        run, src, reads = (case[k] for k in ("caller_comparison", "public_source", "independent_split_reads"))
        require(run["cell_line"] == reads["cell_line"] == cell and run["paper_version"] == "2.3.0" and
                run["star_version"] == runtime["star"] and run["package_sha256"] == jar and
                run["qualified_runtime_sha256"] == dict(star=runtime["star_sha256"], arriba=runtime["arriba_sha256"]),
                "Wrong P089 binary, package or sample: " + cell)
        require(src["accession"] == run["source"]["run"] == accession and src["ena_read_pairs"] == run["processed_pairs"] == pairs and
                len(src["fastqs"]) == 2 and all(f["read_records"] == pairs for f in src["fastqs"]) and
                src["source_sra"]["sha256"] == archives[accession + ".sra"]["sha256"], "Incomplete P089 library: " + cell)
        require(set(run["tables"]) == set(TABLES) and reads["SA_tagged_alignment_records_scanned"] > 0 and
                set(reads["genes"]) == {partner, "ZCCHC7"}, "Incomplete P089 original reports or split-read scan: " + cell)
        require([r["phase"] for r in case["completed_phases"]] == ["align", "call", "compare", "reads"] and
                all(r["exit"] == 0 for r in case["completed_phases"]), "P089 computation did not complete: " + cell)
        for name in TABLES:
            record = run["tables"][name]
            require_sha(record["sha256"], "Invalid P089 table checksum")
            require(record["bytes"] > 0 and record["rows"] == sum(record["confidence"].values()), "P089 table size differs")
        regions = reads["regional_arriba_candidates"]
        require(all(r["table"] in TABLES and 1 <= r["row"] <= run["tables"][r["table"]]["rows"] for r in regions),
                "Invalid P089 regional row locator")
        vcf = case["downstream_vcf_comparison"]["results"]["source_table"]
        require(vcf["input_sha256"] == run["tables"][TABLES[0]]["sha256"] and
                vcf["rows"] == run["tables"][TABLES[0]]["rows"] and vcf["breakend_records"] == 2*vcf["rows"],
                "P089 VCF input or paired record count changed")
        results[cell] = dict(accession=accession, completed_pairs=pairs, reported_partner=partner,
                             unique_regional_split_templates=reads["unique_regional_split_templates"],
                             tables={k:dict(rows=run["tables"][k]["rows"], sha256=run["tables"][k]["sha256"],
                                            reported_gene_pair_rows=len(run["tables"][k]["reported_partner_pair_rows"]),
                                            regional_candidate_rows=sum(r["table"] == k for r in regions)) for k in TABLES},
                             native_vcf_breakends=vcf["breakend_records"], native_vcf_sha256=vcf["equal_vcf_sha256"])
    return dict(edition="2.3.0", results=results, source_coordinate_scope=study["article_scope"],
                primary_tumor_access=study["controlled_primary_tumors"])


def lymphoma_endpoints(data, study_summary):
    study = DIRECTORY / "P089-STUDY.json"
    require(data["study_sha256"] == digest(study) and data["source_figures_sha256"] == digest(DIRECTORY / "PUBLISHED-FIGURES.json")
            and set(data["cell_lines"]) == set(STUDIES), "Lymphoma panel does not reference the compared studies and figure")
    expected = {"SUDHL6": {"1": 235, "2": 103, "3": 12}, "RCK8": {"38": 9}}
    for cell, endpoints in data["cell_lines"].items():
        case = study_summary["results"][cell]
        require(endpoints["passing_fusions"] == case["tables"][TABLES[0]]["rows"]
                and endpoints["discarded_fusions"] == case["tables"][TABLES[1]]["rows"]
                and endpoints["passing_rows_matching_transcript_features"] == len(expected[cell])
                and endpoints["exact_split_templates_by_matching_row"] == expected[cell], "Wrong lymphoma endpoint membership")
        case["matching_passing_rows_exact_templates"] = endpoints["exact_split_templates_by_matching_row"]
    regional, = data["cell_lines"]["RCK8"]["passing_regional_rows"]
    require(regional["CD274_three_prime_UTR_in_called_transcript"] and regional["bp_downstream_of_reference_ZCCHC7_end"] == 32369
            and regional["opposite_to_CD274_in_reference_gene_orientation"], "The regional CD274 call differs from the comparison")
    study_summary["results"]["RCK8"]["bp_downstream_of_reference_ZCCHC7_end"] = regional["bp_downstream_of_reference_ZCCHC7_end"]


def verify_retention(receipt, expected):
    retained = {f["file"]: f["uncompressed_sha256"] for f in receipt["files"]}
    require(len(retained) == len(receipt["files"]) and retained == expected,
            "The retained files do not match all original scientific reports")
    for item in receipt["files"]:
        require_sha(item["uncompressed_sha256"], "Retained report checksum is invalid")
        require(item["uncompressed_bytes"] > 0, "A retained report is empty")


def qualification():
    names = ("CK397.json", "CK397-JUNCTION-PLACEMENTS.json", "P089-STUDY.json", "CK397-READ-SUPPORT.json", "PUBLISHED-FIGURES.json",
             "CK397-RUN-GCS.json", "P089-ENDPOINTS.json", "P089-RESULTS-RETENTION.json", "CK397-RESULTS-RETENTION.json",
             "PAPER-REFERENCES-GCS.json", "UPSTREAM-RUNTIMES.json", "UPSTREAM-CONTROLS.json",
             "JAVA-QUALIFICATION.json", "MCF7-JUNCTION-PLACEMENTS.json", "SOURCE-ROLES.json")
    absent = [n for n in names if not (DIRECTORY/n).is_file()]
    require(not absent, "Study qualification is pending. Missing " + ", ".join(absent))
    data = {n: json.loads((DIRECTORY/n).read_bytes()) for n in names}
    runtimes = {r["arriba"]:r for r in data["UPSTREAM-RUNTIMES.json"]["profiles"]}
    jar = data["JAVA-QUALIFICATION.json"]["package"]["sha256"]
    controls = {(c["version"], c["dataset"]):c for c in data["UPSTREAM-CONTROLS.json"]["cases"]}
    for version in ("1.2.0", "2.3.0"):
        mcf7, release = (controls[version, key] for key in ("mcf7", "release"))
        require(all(c["jar_sha256"] == jar and all(t["identical_bytes"] for t in c["reports"]) for c in (mcf7, release))
                and release["target_gene_pairs_accepted"] == ["BCR::ABL1"] and mcf7["target_calls_accepted"] == 4 and
                len(mcf7["target_gene_pairs_accepted"]) == 3, "Original release or MCF-7 controls differ")
        junctions = data["MCF7-JUNCTION-PLACEMENTS.json"]["comparisons"][version]
        require(len(junctions) == 4 and all(r["same_sequence_between_fixed_flanks"] for r in junctions),
                "MCF-7 independent junction sequences differ")
    archive, = [o for o in data["CK397-RUN-GCS.json"]["objects"] if o["relative"] == "reads/ERR13632337.sra"]
    aml = ck397(data["CK397.json"], data["CK397-READ-SUPPORT.json"], digest(DIRECTORY/"PUBLISHED-FIGURES.json"),
                archive, runtimes["1.2.0"], jar)
    placement = data["CK397-JUNCTION-PLACEMENTS.json"]
    require(placement["case_sha256"] == digest(DIRECTORY/"CK397.json") and
            placement["figure_sha256"] == digest(DIRECTORY/"PUBLISHED-FIGURES.json") and
            placement["reference_join_bases"] == 202 and
            placement["reference_join_sha256"] == "095cca5946f2bd8f0432300820897c3e43f5c4ec318e669bc9e638fdbed5efa9" and
            placement["same_join_offsets_moving_both_breakpoints"] == [0, 1, 2, 3] and
            set(placement["results"]) == set(TABLES), "The independent CK397 breakpoint placement comparison changed")
    aml["same_join_offsets"] = placement["same_join_offsets_moving_both_breakpoints"]
    for name, candidates in placement["results"].items():
        aml["tables"][name]["same_reference_join_rows"] = sum(r["ref_joins_equal_in_figure_orientation"] for r in candidates)
        aml["tables"][name]["printed_sequence_spans_transcript_rows"] = sum(
            r["printed_sequence_spans_caller_transcript_junction"] is True for r in candidates)
    bcell = lymphoma(data["P089-STUDY.json"], {o["file"]:o for o in data["PAPER-REFERENCES-GCS.json"]["objects"]},
                     runtimes["2.3.0"], jar)
    lymphoma_endpoints(data["P089-ENDPOINTS.json"], bcell)
    retained = data["CK397-RESULTS-RETENTION.json"]
    require(retained["replay_sha256"] == placement["case_sha256"] and
            retained["placement_evidence_sha256"] == digest(DIRECTORY / "CK397-JUNCTION-PLACEMENTS.json"),
            "Retained CK397 outputs refer to a different study run")
    star = placement["star_chimeric_alignments"]
    aml["distinct_sequence_equivalent_star_split_templates"] = star["distinct_sequence_equivalent_split_templates"]
    verify_retention(retained, {**{n + ".gz": aml["tables"][n]["sha256"] for n in TABLES},
                                "Chimeric.out.junction.gz": star["source_table_sha256"]})
    retained = data["P089-RESULTS-RETENTION.json"]
    require(retained["qualification_sha256"] == digest(DIRECTORY / "P089-STUDY.json"),
            "Retained lymphoma outputs refer to a different study run")
    expected = {}
    for cell, result in bcell["results"].items():
        expected.update({f"{cell}/{n}.gz": result["tables"][n]["sha256"] for n in TABLES})
        expected[f"{cell}/fusions.vcf.gz"] = result["native_vcf_sha256"]
    verify_retention(retained, expected)
    return dict(schema_version=1, operation="arriba-call", qualified_jar_sha256=jar, P082=aml, P089=bcell,
                evidence_sha256={n:digest(DIRECTORY/n) for n in names})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    product = qualification()
    target = DIRECTORY/"QUALIFICATION.json"
    if args.write:
        target.write_text(json.dumps(product, indent=2) + "\n", encoding="utf-8", newline="\n")
    else:
        require(json.loads(target.read_bytes()) == product, "Arriba study qualification changed")
    print("Verified original/packaged Arriba comparisons for CK397 and both lymphoma cell lines.")
