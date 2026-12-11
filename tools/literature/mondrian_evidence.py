"""Validate the study evidence and original workflow qualification at a specific Git commit."""
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess

from dragen_catalog import raw_git
from paper_role_publication import require

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/mondrian/"
TOOLS = "tools/literature/mondrian/"


def verify_evidence(commit):
    require(re.fullmatch("[0-9a-f]{40}",commit or "") is not None,"Expected a full scientific commit")
    paths = subprocess.check_output(["git","ls-tree","-r","--name-only",commit,"--",DOC,TOOLS,
        "src/main/java/org/jlinalg/cli","src/test/java/org/jlinalg/cli"],cwd=ROOT,text=True).splitlines()
    paths = [p for p in paths if (p.startswith((DOC,TOOLS)) or p.rsplit("/",1)[-1].startswith(("Mondrian","WarpExome"))
             or p.endswith("/JLinAlgCli.java")) and p.rsplit("/",1)[-1] not in
             {"check_catalog.cjs","CATALOG-SCOPE.json","REGISTRY.json","CLEANUP.md"}]
    hashes = {p:sha256(raw_git(commit,p)).hexdigest() for p in paths}

    def read(name):
        return json.loads(raw_git(commit,DOC+name+".json"))

    article = read("ARTICLE-SOURCE")
    refs = read("STUDY-REFERENCES")["references"]
    require(article["doi"]=="10.1038/s41586-026-11048-8" and article["methods"]["index"]==62
            and article["reported_mondrian_version"] is None,"Paper provenance or reported version changed")
    require(len({r["name"] for r in refs})==len(refs) and
            {"P011-alignment-inputs.tsv","alignment_testdata.tar.gz","mondrian-ref-20-22.tar.gz","BAM-RANGES.json",
             "result_reference.tar.gz","P011-SRA-runinfo.csv","mmej-ecdna.tar.gz","GCF_000001405.25_GRCh37.p13_assembly_report.txt"}
             <= {r["name"] for r in refs} and all(s["full_byte_readback"] and str(s["generation"]).isdigit()
            and len(s["sha256"])==64 for s in refs),"Missing source readback")
    release = read("WDL-SOURCES")
    require(release["release"]=="v0.0.93" and len(release["files"])==14,"Wrong restored WDL bundle")
    local = read("LOCAL-VALIDATION")
    jar = local["jar_sha256"]
    require(local["status"]=="PASS" and not local["github_actions_used"] and
            sum(int(t["tests"]) for t in local["suite_counts"])>=21 and
            all(all(int(t[k])==0 for k in ("failures","errors","skipped")) for t in local["suite_counts"]),
            "Local CLI regression failure or missing suite")
    native = read("NATIVE-VALIDATION")
    profiles = native["qualified_profiles"]
    projected, original = profiles["p011-records"], profiles["somatic-records"]
    require(native["jar_sha256"]==jar and projected["prediction_rows"]==193899 and projected["records"]==266806
            and projected["missing_rearrangement_column"] and projected["all_ten_fields_exact"]
            and original["records"]==350 and original["all_ten_fields_exact"] and not original["missing_rearrangement_column"]
            and native["strict_P011_missing_column_result"]=="FAIL2 without records.tsv",
            "Incorrect source agreement or missing-annotation admission")
    require(profiles["sa123-counts"]["compared_groups"]==0 and profiles["tagged-counts"]["unique_read_count"]==5
            and [profiles[k]["matched_file_roles"] for k in ("alignment-bound","breakpoint_calling","breakpoint_calling_destruct")]==[26,21,21],
            "Original input manifest or deduplication comparison differs")
    require(read("NATIVE-STUDY-ARCHIVE")["source_record_body_sha256"]==projected["reference_and_native_body_sha256"],
            "Archived study record bytes differ")
    study = read("STUDY-VALIDATION")
    study_archive = read("STUDY-ARCHIVE")
    require(study["jar_sha256"]==jar and study["all_published_cell_row_counts_exact"]
            and study["fully_downloaded_deposited_bams"]==0 and len(study["per_run"])==4
            and sum(r["released_cells"] for r in study["per_run"])==3558
            and sum(r["released_rows"] for r in study["per_run"])==1420302
            and study_archive["status"]=="PASS" and study_archive["cell_library_pairs"]==3558,
            "Published study count table differs")
    bam = read("BAM-AUDIT")
    require(bam["jar_sha256"]==jar and bam["verifier_sha256"]==hashes[TOOLS+"check_bam_audit.py"] and
            bam["java_comparison"]=="passed aggregates and all per-cell counts" and len(bam["runs"])==4,
            "Missing independent BAM check")
    require({r["prefix_sha256"] for r in bam["runs"]} <= {r["sha256"] for r in refs} and
            all(r["records"]==r["with_CB"]==r["with_RG"]==1000 and r["release_only_cells"]==0 for r in bam["runs"])
            and sum(r["shared_cells"] for r in bam["runs"])==3558 and sum(r["header_only_cells"] for r in bam["runs"])==138,
            "BAM roster and release crosswalk changed")
    archived = read("BAM-ARCHIVE")
    require(archived["full_member_readback"] and len(archived["members_sha256"])==21,"Incomplete BAM archive")
    alignment = read("ALIGNMENT-CONTROL")
    ac = alignment["counts"]
    require(alignment["status"]=="PASS" and alignment["jar_sha256"]==jar and alignment["workflow_status"]["exit_code"]==0
            and alignment["source_reference_comparator"]["passes"] and alignment["source_reference_comparator"]["exit_code"]==0
            and alignment["declared_products_published"]==15 and ac["alignment_records"]==17614
            and ac["compared_alignment_fields"]==92 and ac["compared_gc_fields"]==306,
            "Original packaged alignment or official comparator failed")
    original = read("UPSTREAM-VALIDATION")
    called = original["packaged_breakpoint"]
    somatic, vcf = called["somatic_vs_authors_ci"], called["vcf"]
    require(original["frozen_jar_sha256"]==jar and called["source_workflow_status"]=="Succeeded" and len(called["successful_physical_tasks"])==5
            and len(called["returned_files"])==original["published_products"]["product_count"]==6 and original["published_products"]["all_same_as_original"]
            and somatic["published_rows"]==216 and somatic["shared_oriented_pairs"]==216 and not somatic["differing_columns_on_shared_pairs"]
            and vcf["records"]==350 and vcf["indexed_query_counts"]=={"20":264,"21":86,"22":0} and sum(vcf["indexed_query_counts"].values())==vcf["records"]
            and called["joint_before_somatic"]["breakpoints"]["same_oriented_breakend_pairs"]==313
            and called["joint_before_somatic"]["libraries"]["identical_rows_in_order"]
            and original["independent_java_comparison"]["matching_unique_read_count"]==3868
            and original["independent_java_comparison"]["matching_prediction_cell_groups"]==313,
            "Original breakpoint workflow, comparison or output readback failed")
    workflows = read("WORKFLOW-QUALIFICATION")
    require(workflows["jar_sha256"]==jar and workflows["upstream_credit_verified"]
            and workflows["historical_study_reproduced"] is False,"Original workflow evidence missing")
    required_receipts = {"UPSTREAM-VALIDATION.json","ALIGNMENT-CONTROL.json","STUDY-VALIDATION.json","NATIVE-VALIDATION.json","BAM-AUDIT.json"}
    receipt_names = [r["name"] for r in workflows["receipts"]]
    require(required_receipts <= set(receipt_names) and len(set(receipt_names))==len(receipt_names),
            "Missing or duplicate named workflow evidence")
    for ref in workflows["receipts"]:
        require(hashes[DOC+ref["name"]]==ref["sha256"],"Changed workflow evidence "+ref["name"])
    return dict(scientific_commit=commit,jar_sha256=jar,article=article,files_sha256=hashes,
                qualified_scope=workflows["qualified_scope"],summary=workflows["summary"],
                native_commands=["mondrian manifest","mondrian cell-counts","mondrian vcf-records",
                                 "mondrian study","mondrian bam-audit"],
                upstream_commands=["mondrian run"],full_study_workflows_reproduced=False)
