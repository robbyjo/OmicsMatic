"""Verify the two Allen MapMyCells study uses and the bounded public command before awarding one family."""

import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
from xml.etree import ElementTree as ET

import gwas_e2g_benchmarking_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "be67d7967d2f32283defc53d2fdfaba96c544e27"
STUDY_PRODUCER = "7d8edd4d10e2d907bea1229b14741a7484873af7"
TOOL = "mapmycells"
DIR = "docs/literature/mapmycells/"
SOURCE, SCOPE, REGISTRY = (DIR + f for f in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json"))
GUIDE = "literature/mapmycells/WORKFLOW.md"
ENTRY = "src/main/java/org/jlinalg/cli/MapMyCellsCli.java"
NOTICE = "mapmycells-taxonomy-notice"
COMMIT = "d79f2a5a0780170be392da3ba0e7d0eb86a36238"
TARGETS = {
    "P018": {22: "63ec1515dec9b8dcf81c9264e20e29362667c6a983d9608fcbf4479598acab6e",
             54: "00e8e1fa413a1504c3311fae61d4dcbe08382de5935552c17d52f469c7870208"},
    "P158": {28: "fe4a48372e4d69c8e930c737612330e6dfb203b8e8bad97cb856660c40fa86b0"}}
METHODS = {
    "P018": "The authors submitted a visual-cortex single-nucleus RNA count matrix to Allen's hierarchical mapper with the 10x Whole Mouse Brain taxonomy CCN20230722. They used class, subclass and supertype annotations for cortical cell selection, then mapped the selected cells again.",
    "P158": "The authors used MapMyCells to annotate cells from a scATAC-seq gene-activity matrix and to assign cell identities in a separate scRNA-seq workflow."}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def read(path):
    return json.loads((ROOT / path).read_bytes())


def totals():
    prev = prior.totals()
    return dict(prev, scoped_families=prev["scoped_families"] + 1, upstream=prev["upstream"] + 1,
                missing_labels=prev["missing_labels"] - 1)


def audit(cache, papers):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    references = read(DIR + "P018-AUTHOR-CODE.json")
    # JATS reference labels can appear immediately after the tool name, e.g. MapMyCells48.
    rx = re.compile(r"\bmap[\s-]*my[\s-]*cells(?=\b|\d)", re.I)
    seen, roles = {}, {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(sha(raw) == paper["xml_sha256"], "Changed primary article: " + pid)
        doc = ET.fromstring(raw)
        found = [p for p in paragraphs(doc) if rx.search(p["text"])]
        if not found:
            continue
        seen[pid] = {p["paragraph_index"]: sha(p["text"].encode()) for p in found}
        if pid not in TARGETS:
            continue
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        primary, = [p for p in found if p["paragraph_index"] == obs["evidence_paragraph_index"]]
        require(sha(primary["text"].encode()) == obs["evidence_paragraph_sha256"], "Existing source observation differs")
        if pid == "P018":
            require("CCN20230722" in primary["text"] and "Hierarchical" in primary["text"] and
                    len(references["query"]["named_jobs"]) == 2, "Changed historical reference or mapping mode")
            inputs = ["single-nucleus RNA counts in AnnData.X"]
            settings = {"algorithm_reported": "Hierarchical Mapping", "reference_taxonomy_reported": "CCN20230722",
                        "author_script": DIR + "P018-AUTHOR-CODE.json", "study_data": "GSE298814",
                        "first_run_public_counts": {"classes": 8, "subclasses": 25},
                        "second_run_source": "GEO vc_3.rds stores raw counts and per-nucleus labels from the second mapping."}
        else:
            require(len(rx.findall(primary["text"])) == 2 and "gene activity matrix" in primary["text"]
                    and "For scRNA-seq" in primary["text"], "The two P158 inputs require a new source review")
            inputs = ["scATAC-seq-derived gene activity", "scRNA-seq"]
            settings = {"algorithm_reported_in_article": None, "reference_taxonomy_reported_in_article": None,
                        "study_data": "GSE299742", "code_availability_citation": "10.5281/zenodo.16834059",
                        "author_code_version_doi": "10.5281/zenodo.16834060",
                        "author_code_commit": "3b37a39fe3568878302a5a6efc89c4cff9ac8173",
                        "author_code_mapping_method": "Hierarchical Mapping",
                        "author_code_reference_taxonomy": "10x Whole Mouse Brain CCN20230722",
                        "author_input_by_modality": {"ATAC": "raw Signac gene-activity counts", "RNA": "per-sample SCT-corrected counts"}}
        roles[pid] = {"use_summary": METHODS[pid], "paper_doi": paper["doi"], "pmcid": paper["pmcid"],
                      "fulltext_url": paper["fulltext_url"], "primary_xml_sha256": paper["xml_sha256"],
                      "primary": {"section": primary["section"], "paragraph_index": primary["paragraph_index"],
                                  "paragraph_sha256": obs["evidence_paragraph_sha256"]},
                      "matching_contexts": [{"index": p["paragraph_index"], "section": p["section"],
                           "paragraph_sha256": seen[pid][p["paragraph_index"]]} for p in found],
                      "named_input_modalities": inputs, "historical_software_release": None, **settings}
    portal = {"P059": {17: "11c8fced262ba24406cc4785ff5980c583961fb4662177e38683f3921a47323d"}}
    require(seen == {**TARGETS, **portal}, "Complete study-text census differs; locate and review new occurrences")
    return {"previous_catalog": BASE, "articles_checked": len(papers), "matching_rule": rx.pattern,
            "previous_inventory_status": "missing", "historical_software_versions_reported": 0,
            "resource_contexts": {"P059": {"doi": "10.1038/s41586-023-06812-z", "primary_paragraph": 17,
                 "paragraph_sha256": portal["P059"][17], "analysis_use_added": False,
                 "role": "The authors introduced their portal for other researchers to upload data and cited scrattch.mapping."}},
            "paper_tool_observations": 2, "roles": roles, "previous_review": "docs/literature/cellex/SOURCE-ROLES.json"}


def check_source(cache, apply):
    raw = encode(audit(cache, json.loads(baseline(META[0]))))
    location = ROOT / SOURCE
    if apply and not location.exists():
        with location.open("xb") as f:
            f.write(raw)
    require(location.is_file() and location.read_bytes() == raw, "Compact source record differs from the full paper review")
    return json.loads(raw)


def handover(raw, n, detail, action):
    heading, intro, body = raw.decode().split("\n\n", 2)
    for template, key in (("**{} tool families**", "scoped_families"), ("{} upstream integrations", "upstream"),
                          ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing predecessor count: " + old)
        intro = intro.replace(old, template.format(n[key]))
    old = prior.REGISTRY.removeprefix("docs/literature/")
    require(intro.count(old) == 1, "Missing predecessor registry in handover")
    intro = intro.replace(old, REGISTRY.removeprefix("docs/literature/"))
    blocks = body.split("\n\n")
    require(sum(s.startswith("**Implement MapMyCells next.**") for s in blocks) == 1, "Missing predecessor MapMyCells queue")
    blocks = [s for s in blocks if not s.startswith("**Implement MapMyCells next.**")]
    note = detail + " " + action + " [Commands and comparisons](mapmycells/WORKFLOW.md)"
    priority = ("**Implement OmniPath next.** One reusable human interaction export supports two independently testable "
                "paper uses. Pin its release and resource licenses, then compare ligand–receptor pairs for P010 "
                "and transcription-factor–target pairs for P169 with the original client, including direction and source. "
                "MaxQuant (6 papers) remains skipped pending a licensed archive. Guppy (5) needs its basecaller and raw signal, "
                "DRAGEN (4) needs a licensed platform and matching inputs, and ColabFold (4) needs the paper-specific "
                "prediction backend and a comparable original result. "
                "[P010](https://doi.org/10.1038/s41586-025-09873-4) · [P169](https://doi.org/10.1038/s41588-024-01900-w) · "
                "[Resource-specific terms](https://omnipathdb.org/info)")
    return "\n\n".join([heading, intro, note, priority, *blocks]).encode()


def transition(cache):
    before = {k: baseline(k) for k in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Previous counts differ")
    roles = check_source(cache, False)["roles"]
    scope = qualify()
    detail = scope["implementation_scope"]
    action = scope["required_actions"]
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == sorted(roles) and item["implementation_status"] == provider["current_coverage"] == "missing",
            "Stored tool credit or paper membership changed")
    for p in papers:
        pid = p["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in p["tools"] if r["tool_id"] == TOOL]
        review, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == p["pmcid"]]
        for r in (obs, review):
            require(r["evidence_paragraph_sha256"] == role["primary"]["paragraph_sha256"], "Recheck recorded primary anchor")
            r.update(use_summary=role["use_summary"], implementation_scope_note=scope["paper_notes"][pid],
                     source_role_qualification={"record": SOURCE, "operation": "Reference taxonomy assignment",
                                                "reported_edition": None, "comparison_record": DIR + "STUDY-COMPARISON.json"})
    status = "upstream-adapter-validated"
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=detail)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=detail,
                validation_note=action, source_role_qualification=SOURCE, public_CLI_available=True, global_CLI_dispatch_available=True,
                public_commands=["mapmycells map", "mapmycells summarize"], current_documentation="docs/" + GUIDE,
                current_qualification=SCOPE, new_scoped_integration_credit=1, new_native_family_credit=0, new_upstream_family_credit=1)
    n = totals()
    statuses = Counter(t["implementation_status"] for t in inventory)
    summary.update(current_effective_registry=REGISTRY, mapmycells_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], upstream=n["upstream"],
                including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    corrected = reconcile_named_coverage(inventory, registry)
    require(not any(corrected["provider_fields_corrected"].values()) and validate(papers, inventory, summary, ledger, registry) == n,
            "Unexpected provider differences or aggregate census")
    for rows, path, key in ((inventory, META[1], "id"), (registry, prior.REGISTRY, "id"), (ledger["reviews"], META[7], "tool_id")):
        previous = json.loads(before[path])
        if path == META[7]:
            previous = previous["reviews"]
        require([r for r in rows if r[key] != TOOL] == [r for r in previous if r[key] != TOOL], "Unrelated entry changed: " + path)
    def remove_tool(rows):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in rows]
    require(remove_tool(papers) == remove_tool(json.loads(before[META[0]])), "Unrelated paper changed")
    scope.update(previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing", qualified_family_credit=1,
                 new_native_family_credit=0, new_observations=0, counts=n)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], REGISTRY, SCOPE], [papers, inventory, summary, ledger, registry, scope])}
    after[HANDOVER] = handover(before[HANDOVER], n, detail, action)
    metrics = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, "
               f"{n['upstream']} upstream) · 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("MapMyCells reference-based cell annotation", metrics, detail, action, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    update_checksums(before, after)
    return before, after


def check_software(build, runtime):
    require(build["upstream_version"] == runtime["release"] == "1.5.5" and
            build["upstream_commit"] == runtime["source_commit"] == COMMIT and runtime["status"] == "PASS",
            "Source runtime and packaged release differ")
    producers = {r["jar_sha256"]: r for r in build["qualified_producers"]}
    first = json.loads(subprocess.check_output(["git", "cat-file", "blob", STUDY_PRODUCER + ":" + DIR + "BUILD.json"], cwd=ROOT))
    require(producers[first["jar_sha256"]]["source_checkpoint"] == STUDY_PRODUCER and
            producers[first["jar_sha256"]]["jar_bytes"] == first["jar_bytes"] and
            build["jar_sha256"] != first["jar_sha256"] and producers[build["jar_sha256"]]["jar_bytes"] == build["jar_bytes"],
            "Initial or final software build lineage differs")
    require(len(runtime["source_file_sha256"]) == runtime["source_modules_and_data_files"] == 119 and
            "cli/from_specified_markers.py" in runtime["source_file_sha256"], "Incomplete original source inventory")
    require(build["jar_bytes"] > 0 and re.fullmatch("[a-f0-9]{64}", build["jar_sha256"]), "Invalid JAR identity")
    require(sum(t["tests"] for t in build["tests"].values()) >= 9 and
            all(not any(t[k] for k in ("errors", "failures", "skipped")) for t in build["tests"].values()),
            "Focused Java tests incomplete")
    exits = {"help": 0, "version": 0, "native_summary_of_original_format": 0, "invalid_taxonomy_membership": 2,
             "summary_no_clobber": 2, "map_no_clobber": 2, "unsupported_normalization": 2,
             "summary_missing": 3, "missing_h5ad": 3, "missing_interpreter": 3, "uninstalled_mapper_from_real_python": 3}
    require(all(build["packaged_checks"].get(k) == v for k, v in exits.items()), "Packaged success/skip/failure differs")
    require(all(sha((ROOT / p).read_bytes()) == h for p, h in build["sources"].items()), "Build source changed")
    driver = "org/jlinalg/omics/mapmycells/driver.py"
    require(build["sha256_packaged_resources"][driver] == build["sources"]["src/main/resources/" + driver] and
            all("org/jlinalg/cli/" + n + ".class" in build["sha256_packaged_class"]
                for n in ("JLinAlgCli", "MapMyCellsCli", "MapMyCellsAssignments")),
            "Compiled dispatch, native summary or packaged Allen driver missing")


def check_canonical(control, build, refs):
    require(control["status"] == refs["status"] == "PASS" and control["jar_sha256"] == build["jar_sha256"] and
            (control["version"], control["commit"]) == ("1.5.5", COMMIT), "Canonical example used a different release")
    require((refs["atlas"], refs["taxonomy"], refs["reference_release"]) == ("WMB-10X", "CCN20230722", "20240831") and
            len(refs["files"]) == 3 and control["source_inputs_sha256"] == {k: v["sha256"] for k, v in refs["files"].items()} and
            all(v["full_generation_readback_verified"] and v["generation"].isdigit() and
                v["uri"] + "#" + v["generation"] in v["restore"] for v in refs["files"].values()),
            "Control inputs differ from the archived reference or complete example")
    require((control["cells"], control["genes"], control["levels"], control["cell_level_records"]) == (10000, 550, 4, 40000) and
            all(control[k] == 0 for k in ("original_exit", "packaged_exit", "standalone_summarize_exit")),
            "Incomplete canonical original, packaged mapping or standalone summary")
    checks = ("all_assignment_confidence_and_runner_values_equal", "original_and_packaged_csv_byte_equal",
              "taxonomy_and_marker_sets_equal", "all_native_fields_checked")
    require(all(control[k] is True for k in checks) and control["runner_up_rows"] > 0 and
            0 <= control["max_summary_mean_absolute_error"] < 1e-12 and
            set(control["direct_inferred_by_level"]) == set(control["hierarchy"]) and
            all(sum(v.values()) == control["cells"] for v in control["direct_inferred_by_level"].values()),
            "Canonical assignments, runner-ups, native confidence, reference nodes or summary differ")


def check_studies(study, build):
    require(study["package_sha256"] == build["jar_sha256"] and study["package_bytes"] == build["jar_bytes"] and
            study["mapper_version"] == "1.5.5" and study["software_commit"] == COMMIT,
            "Study comparisons used a different package or mapper")
    cases = study["paper_cases"]
    require("P018" in cases and "P158-RNA" in cases, "Missing a study RNA comparison")
    for case in (cases["P018"], cases["P158-RNA"]):
        result, prep = case["direct_vs_packaged"], case["prepared_input"]
        require(result["status"] == "PASS" and len(result["hierarchy"]) == 4 and
                result["cells"] == result["equal_per_cell_full_json_records"] == prep["query_cells"] > 0 and
                result["level_records"] == result["cells"] * 4 and result["runner_up_records"] > 0 and
                result["native_assignments_and_confidence_fields_equal"] is True and
                set(result["node_and_marker_set_sha256"]) == {"marker_genes", "taxonomy_tree"},
                "Some original study assignments, taxonomy, runner-ups or confidence values differ")
    historical = cases["P018"]["comparison_to_deposited_names"]
    n = cases["P018"]["direct_vs_packaged"]["cells"]
    require(n == 21144 and set(historical) == {"class", "subclass", "supertype", "cluster"} and
            all(v["matched_ids"] == n == v["equal_names"] + v["different_names"] and
                0 <= v["equal_names"] <= n and v["fraction_equal"] == v["equal_names"] / n for v in historical.values()),
            "Deposited second-pass cell IDs or historical label accounting differs")
    require(cases["P018"]["prepared_input"]["query_genes"] == 24839, "P018 second-pass gene membership changed")
    p158 = cases["P158-RNA"]["prepared_input"]
    require((p158["input_cells"], p158["query_cells"], p158["query_genes"]) == (82954, 52266, 22865) and
            len(p158["deposited_biological_samples"]) == 10 and p158["article_reported_biological_samples"] == 9 and
            p158["technical_test_cells_excluded"] == 113 and
            not p158["historical_mapper_ledger_supplied"] and "comparison_to_deposited_names" not in cases["P158-RNA"],
            "Recheck P158 historical label availability, cohort or QC scope")
    return {k: v["equal_names"] for k, v in historical.items()}, p158["query_cells"]


def check_atac(control, references, build):
    require(control["status"] == references["status"] == "PASS" and control["jar_sha256"] == build["jar_sha256"] and
            control["accession"] == "GSM9045358" and control["original_exit"] == control["packaged_exit"] == 0,
            "ATAC control producer, accession or execution changed")
    cells, genes = control["query_shape"]
    require(cells == control["gene_activity"]["barcodes"] == 4647 and genes > 0 and len(control["hierarchy"]) == 4 and
            control["cell_level_rows"] == 4 * cells and all(control[k] for k in
            ("all_extended_assignment_confidence_runners_equal", "original_and_packaged_csv_byte_equal",
             "native_assignment_rows_checked", "reference_and_marker_sets_equal", "complete_unique_cell_level_pairs_verified",
             "native_confidence_and_directness_equal", "native_runner_up_ranks_and_values_equal")),
            "Incomplete ATAC control equivalence")
    require(len(references["references"]) == 4 and all(x["full_generation_readback_verified"] and
            x["uri"] + "#" + x["generation"] in x["restore"] for x in references["references"]),
            "ATAC input or GRCm38 annotation is missing its immutable readback")
    return {"accession": control["accession"], "cells": cells, "genes": genes, "cell_level_rows": control["cell_level_rows"],
            "runner_up_rows": control["runner_up_rows"], "original_gene_activity_matrix_available": False}


def check_p158_controls(records, build):
    refs = records["P158-ATAC-REFERENCES.json"]
    symbols, ids = (check_atac(records[key], refs, build) for key in
                    ("P158-ATAC-COMPARISON.json", "P158-ATAC-ENSEMBL-COMPARISON.json"))
    historic = records["P158-ATAC-AUTHOR-COMPARISON.json"]
    require(historic["status"] == "PASS" and historic["accession"] == symbols["accession"] and
            historic["query_sha256"] == records["P158-ATAC-COMPARISON.json"]["input_query_sha256"] and
            historic["alternate_query_sha256"] == records["P158-ATAC-ENSEMBL-COMPARISON.json"]["input_query_sha256"] and
            historic["all_raw_matrix_entries_equal_between_symbol_and_ensembl_runs"] and
            (symbols["runner_up_rows"], ids["runner_up_rows"]) == (18258, 18504) and
            historic["cellranger_filtered_barcodes"] == symbols["cells"] == ids["cells"] and
            historic["one_to_one_matched_barcodes"] == historic["deposited_control_barcodes"] == 4217 and
            historic["deposited_control_unmatched"] == 0 and historic["released_filtered_without_author_metadata"] == 430 and
            historic["same_reconstructed_subclass_and_probability_on_both_software_routes"],
            "ATAC subclass comparison does not account for all historical barcodes")
    matched = historic["one_to_one_matched_barcodes"]
    require(0 <= historic["matched_both"] <= min(historic["matched_subclass_name"], historic["matched_subclass_probability"]) and
            max(historic["matched_subclass_name"], historic["matched_subclass_probability"]) <= matched and
            all(historic[k]["cells"] == matched and historic[k]["exact_matches"] == 0
                for k in ("qc_raw_activity_total_vs_nCount_RNA", "qc_nonzero_activity_features_vs_nFeature_RNA")),
            "Historical label, bootstrap or QC accounting differs")
    sct = records["P158-RNA-SCT-COMPARISON.json"]
    run = sct["mapping"]
    require(len(sct["fits"]) == 5 and all(x["status"] == "completed" for x in sct["fits"]) and
            sum(x["cells"] for x in sct["fits"]) == run["cells"] and
            sct["combined"]["all_saved_corrected_sample_count_blocks_exact_after_seurat_merge"] and
            (run["cells"], run["features"], run["native_assignment_records"], run["native_runner_up_records"]) ==
            (28076, 20339, 112304, 108039) and
            sct["status"] == run["status"] == "PASS" and sct["jar_sha256"] == run["jar_sha256"] == build["jar_sha256"] and
            run["original_exit"] == run["packaged_exit"] == 0 and len(run["hierarchy"]) == 4 and
            run["native_assignment_records"] == run["cells"] * 4 > 0 and run["native_runner_up_records"] > 0 and
            all(run[k] is True for k in ("all_extended_cell_results_equal", "taxonomy_markers_unmapped_count_equal",
                "original_and_packaged_csv_byte_equal", "native_assignment_fields_and_confidence_equal", "native_runner_ups_equal")) and
            run["authors_historical_RNA_barcode_assignments_available"] is False,
            "P158 corrected RNA control did not verify every original assignment and confidence record")
    return {"atac_symbol_query": symbols, "atac_ensembl_query": ids, "historical_atac_barcodes": matched,
            "historical_atac_same_subclass": historic["matched_subclass_name"],
            "historical_atac_same_probability": historic["matched_subclass_probability"],
            "historical_atac_same_both": historic["matched_both"], "rna_sct_cells": run["cells"],
            "historical_atac_QC_exact_matches": {k: historic[k]["exact_matches"] for k in
                     ("qc_raw_activity_total_vs_nCount_RNA", "qc_nonzero_activity_features_vs_nFeature_RNA")},
            "rna_sct_genes": run["features"], "rna_sct_levels_checked": run["native_assignment_records"]}


def qualify():
    evidence = ["BUILD.json", "RUNTIME.json", "REFERENCES.json", "ORIGINAL-COMPARISON.json", "ORIGINAL-LIMITS.json",
                "STUDY-COMPARISON.json", "STUDY-REFERENCES.json", "P018-AUTHOR-CODE.json",
                "P018-REFERENCE-LOCK.json", "P018-REFERENCE-GCS.json", "P158-AUTHOR-REFERENCES.json",
                "P158-ATAC-REFERENCES.json", "P158-ATAC-COMPARISON.json", "P158-ATAC-ENSEMBL-COMPARISON.json",
                "P158-ATAC-AUTHOR-COMPARISON.json", "P158-RNA-SCT-COMPARISON.json"]
    records = {name: read(DIR + name) for name in evidence}
    build, control = records["BUILD.json"], records["ORIGINAL-COMPARISON.json"]
    check_software(build, records["RUNTIME.json"])
    check_canonical(control, build, records["REFERENCES.json"])
    limits = records["ORIGINAL-LIMITS.json"]
    require(limits["status"] == "PASS" and limits["jar_sha256"] == build["jar_sha256"], "Different software limits record")
    cases = {r["case"]: r for r in limits["cases"]}
    single, empty = cases["single-bootstrap"], cases["no-overlap"]
    require(single["passed"] and single["full_results_equal"] and single["csv_bytes_equal"] and
            single["original_result_cells"] == single["packaged_result_cells"] == 24 and
            empty["passed"] and empty["original_result_cells"] == empty["packaged_result_cells"] == 0 and
            (empty["original_exit"], empty["packaged_exit"]) == (1, 2) and "FAIL2" in empty["native_warning"] and
            "no valid marker genes" in empty["original_diagnostic"].lower() and
            "no valid marker genes" in empty["native_warning"].lower(),
            "Single-bootstrap comparison or empty marker failure is unverified")
    study = records["STUDY-COMPARISON.json"]
    matching, rna_cells = check_studies(study, build)
    assays = check_p158_controls(records, build)
    for name, pin in records["P018-REFERENCE-LOCK.json"]["files"].items():
        archive = records["P018-REFERENCE-GCS.json"]["files"][name]
        require(all(pin[k] == archive[k] for k in ("source_url", "bytes", "sha256")) and
                archive["full_generation_readback_verified"] and archive["generation"].isdigit(),
                "P018 study script or workbook restoration record differs")
    source = records["P158-AUTHOR-REFERENCES.json"]
    source_zip, = source["files"].values()
    require(source["metadata"]["git_revision"] == "3b37a39fe3568878302a5a6efc89c4cff9ac8173" and
            source["metadata"]["version_doi"] == "10.5281/zenodo.16834060" and
            source_zip["sha256"] == "2a42be3f62ba3f29202c626080899a169d92f103337b3306acd7f7c0b61a21c5" and
            source_zip["full_generation_readback_verified"] and source_zip["generation"].isdigit(),
            "Author ATAC and RNA source release has no matching immutable readback")
    deposited = records["STUDY-REFERENCES.json"]["objects"]
    require(len(deposited) == 4 and all(v["full_readback"] and
            v["uri"] + "#" + v["generation"] in v["restore"] for v in deposited), "Study query restoration is incomplete")
    require((ROOT / "docs" / GUIDE).is_file(), "Missing public commands and recovery instructions")
    p018_note = ("All four levels of the authors' second-pass labels were compared with the v1.5.5 replay "
                 "for 21,144 matched nuclei. Historical name agreements at class, subclass, supertype and cluster "
                 "were " + ", ".join(f"{matching[k]:,}" for k in ("class", "subclass", "supertype", "cluster")) +
                 ". The historical hosted build and seed are unknown. The authors' first-run query membership is unresolved.")
    p158_note = (f"Direct and packaged v1.5.5 agreed on {rna_cells:,} RNA cells using raw counts from ten samples and "
                 f"{assays['rna_sct_cells']:,} cells using per-sample SCT-corrected counts from five overlapping controls. "
                 "The article reports nine biological samples. GSE299740 supplies no historical RNA barcode labels. "
                 "For the ATAC control, both software routes agreed on 4,647 filtered barcodes. Relative to the "
                 f"4,217 deposited subclass assignments, {assays['historical_atac_same_subclass']:,} reconstructed names and "
                 f"{assays['historical_atac_same_probability']:,} bootstrap probabilities matched. "
                 "The original gene-activity matrix and its GTF annotation revision remain unavailable.")
    scope = ("MapMyCells runs Allen's v1.5.5 hierarchical mapper from an H5AD query, reference statistics and markers. "
             "Java summarizes assignments, confidence and runners-up. The packaged and original software agreed on "
             "all 40,000 taxonomic assignments in Allen's example, the P018 and P158 RNA queries, and the P158 "
             "control ATAC gene-activity query.")
    action = ("SKIP3 means a required input or the Allen runtime is unavailable. Install v1.5.5 for permitted use "
              "and supply the matching reference statistics and markers. For a no-marker FAIL2, check gene identifiers "
              "and retry in a new output directory. P018's hosted version, P158's historical RNA labels and the original "
              "ATAC gene-activity matrix remain unresolved. Reconstructed ATAC activity totals differed for every "
              "historically matched control barcode.")
    return {"status": "upstream-adapter-validated", "paper_notes": {"P018": p018_note, "P158": p158_note},
            "implementation_scope": scope, "required_actions": action, "release": "1.5.5", "commit": COMMIT,
            "public_commands": ["mapmycells map", "mapmycells summarize"], "jar_sha256": build["jar_sha256"],
            "study_producer": {"jar_sha256": study["package_sha256"], "jar_bytes": study["package_bytes"],
                               "same_as_canonical_control": True, "initial_software_build_commit": STUDY_PRODUCER},
            "canonical_example": {"cells": control["cells"], "genes": control["genes"], "levels": control["levels"],
                                  "cell_level_records": control["cell_level_records"], "runner_up_rows": control["runner_up_rows"]},
            "P018_historical_labels_matched_of_21144": matching, "P158_RNA_query_cells": rna_cells,
            "P158_control_comparisons": assays,
            "evidence_sha256": {name: sha((ROOT / DIR / name).read_bytes()) for name in evidence}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--stage", choices=["source", "qualified"], required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    if args.stage == "source":
        record = check_source(args.xml_cache, args.apply)
        print(f"{record['articles_checked']} articles reviewed, two analysis uses and one portal description.")
    else:
        pending = [f for f in ("BUILD.json", "RUNTIME.json", "ORIGINAL-COMPARISON.json", "STUDY-COMPARISON.json",
                               "P158-ATAC-COMPARISON.json", "P158-ATAC-ENSEMBL-COMPARISON.json",
                               "P158-ATAC-AUTHOR-COMPARISON.json", "P158-RNA-SCT-COMPARISON.json")
                   if not (ROOT / DIR / f).is_file()]
        if pending:
            parser.exit(3, "SKIP3. The original and study comparison still needs " + ", ".join(pending) + ". Rerun once available.\n")
        old, new = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, old, new, args.apply)
        print(json.dumps(totals(), sort_keys=True))
