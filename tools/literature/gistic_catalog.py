"""Qualify four native GISTIC result-analysis commands against public outputs and archived article methods."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path
import subprocess

import plotsr_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs
from gistic.study_sources import audit


ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
BASE = "96c5aef41317baaac76f56d772d39b0a4fd3a0a0"
SOURCE_COMMIT = "a0b6f408aa5cb2e0e6e06dc88b74df8fd2faec8c"
PRODUCER = "acd6b7f7a93cfa6ca797277290ab52877df57aef005ed216d5105b33161f03e6"
DIR = "docs/literature/gistic/"
SOURCE, SCOPE, REGISTRY = [DIR + n for n in ("SOURCE-ROLES.json", "CATALOG-SCOPE.json", "REGISTRY.json")]
GUIDE = "literature/gistic/WORKFLOW.md"
ENTRY = "src/main/java/org/jlinalg/cli/GisticCli.java"
NOTICE = "gistic-copy-number-notice"
TOOL = "gistic"
COMMANDS = ["gistic report", "gistic compare", "gistic plot", "gistic marker-profile"]
EVIDENCE = ["BUILD.json", "SOURCE-ROLES.json", "REFERENCES.json", "ORIGINAL-COMPARISON.json",
            "ORIGINAL-MARKER.json", "ORIGINAL-FIGURES.json", "ORIGINAL-FIGURE-REFERENCES.json", "RUNTIME-INTERFACE.json", "STUDY-COMPARISON.json", "STUDY-REFERENCES.json"]
DETAIL = ("Native Java reads GISTIC lesion, gene, arm and score files, compares reported intervals and q-values, "
          "plots genomic score tracks, and computes marker frequencies and mean amplitude from segmented samples. "
          "The four qualified commands cover published outputs and descriptive marker profiles. "
          "GISTIC recurrence significance and peak calling require the original engine.")
ACTION = ("SKIP3 indicates a missing input or runtime. For gistic run, supply a registered local GISTIC executable and "
          "its compatible MATLAB runtime. The registered engine has not been scientifically qualified in this environment. "
          "For FAIL2, check the file schemas, genome build, coordinate units and original GISTIC logs, then retry in a new directory. "
          "Some compact deletion-score intervals span distinct marker-level q-values. Consult the original marker curves for interior positions.")
PAPER_NOTES = {
    "P042": "The authors reported GISTIC 2.0.23 across 1,364 breast cancers. The public thresholded example covers ten regions and 14 profiles. The full historical recurrence analysis remains unverified.",
    "P089": "The article reported GISTIC 2.0. Archived run metadata identify 2.0.23. The native commands compare released tumor-cohort peaks, genes, sample calls and scores. The authors’ converter reproduces both source tables. Four deposited points fall beyond the printed q-axis. Raw segment frequencies differ from some fitted GISTIC frequencies."
}
SNAP = "https://github.com/r3fang/SnapATAC/blob/249f163482c6e4032233ae8dc46a911741de781a/"
PRIORITY = ("**Prioritize legacy SnapATAC next.** P043 used 5-kb accessibility bins for its global mouse-brain UMAP. "
            "P153 used SnapATAC 1.0.0 for its default gene–peak associations and applied a separate model for its uniform comparison. "
            "Start with the original mouse-brain bin matrices and the PBMC gene–peak tutorial. Check the retained cells and bins, "
            "neighbourhoods, candidate pairs and reported P values against the original R package. Its pinned GPL-3.0 source identifies "
            "version 1.0.0. The existing SnapATAC2 family has a separate implementation and use record. "
            "MaxQuant remains skipped pending a licensed archive. [P043](https://doi.org/10.1038/s41586-023-06824-9) · "
            "[P153](https://doi.org/10.1038/s41588-026-02695-8) · [Release metadata](" + SNAP + "DESCRIPTION) · "
            "[License](" + SNAP + "LICENSE) · [Mouse-brain tutorial](" + SNAP + "examples/10X_brain_5k/README.md) · "
            "[PBMC tutorial](" + SNAP + "examples/10X_PBMC_15K/README.md)")


def sha(data):
    return hashlib.sha256(data).hexdigest()


def baseline(path):
    return subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + path], cwd=ROOT)


def read(name):
    return json.loads((ROOT / DIR / name).read_bytes())


def totals():
    n = prior.totals()
    return dict(n, scoped_families=n["scoped_families"] + 1, native=n["native"] + 1, missing_labels=n["missing_labels"] - 1)


def source_record(cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, json.loads(baseline(META[0])))
    source = audit(cache)
    require(source == read("SOURCE-ROLES.json") and source["source_catalog"] == BASE and source["articles_checked"] == 250 and
            source["distinct_paper_tool_uses"] == 2 and set(source["roles"]) == {"P042", "P089"} and
            not source["reference_only_articles"] and source["roles"]["P042"]["version_reported"] == "2.0.23" and
            source["roles"]["P089"]["version_reported"] == "2.0", "Frozen GISTIC study cohort or source roles changed")
    return source


def check_build(build):
    producer = build["jar_sha256"]
    require(build["status"] == "PASS" and producer == PRODUCER and build["source_commit"] == SOURCE_COMMIT and
            build["jar_bytes"] == 250376292, "Missing verified GISTIC producer")
    sources = build["sources"]
    root = "src/main/java/org/jlinalg/cli/"
    expected = {root + n + ".java" for n in ("GisticCli", "GisticTable", "GisticResults", "GisticPeaks", "GisticAnalysis",
                                                "GisticMarkers", "GisticCompare", "GisticPlot", "GisticRuntime", "JLinAlgCli")}
    require(expected | {"src/test/java/org/jlinalg/cli/" + name + ".java" for name in
            ("GisticResultsTest", "GisticCompareTest", "GisticRuntimeTest", "GisticWorkflowTest")} == set(sources), "Incomplete tested native and CLI sources")
    for name, expected_hash in sources.items():
        actual = subprocess.check_output(["git", "cat-file", "blob", build["source_commit"] + ":" + name], cwd=ROOT)
        require(sha(actual) == expected_hash, "Producer source differs at " + name)
    names = {k.rsplit(".", 1)[-1]: v for k, v in build["focused_junit"].items()}
    require({k: len(v) for k, v in names.items()} ==
            {"GisticResultsTest": 6, "GisticCompareTest": 3, "GisticRuntimeTest": 3, "GisticWorkflowTest": 3},
            "Missing parser, interval, scientific workflow or runtime diagnostics tests")
    expected_cases = {"root-help": 0, "native-markers": 0, "native-report": 0, "native-compare": 0, "native-plot": 0,
                      "missing-registered-engine": 3, "missing-input": 3, "overlapping-segment": 2, "invalid-scores": 2}
    require({k: row["exit"] for k, row in build["windows_packaged_cases"].items()} == expected_cases and
            build["upstream_runtime"].startswith("SKIP3."), "Missing registered-runtime skip or packaged command checks")
    adapter = read("RUNTIME-INTERFACE.json")
    require(adapter["jar_sha256"] == producer and adapter["status"] == "PASS" and
            {k: v["exit_code"] for k, v in adapter["cases"].items()} == {"success": 0, "failure": 2, "missing-runtime": 3},
            "The original engine interface and its unqualified runtime status must be preserved")
    return producer


def check_broad(original, markers):
    keys = ("tumors", "peaks", "amp_peaks", "del_peaks", "gene_memberships", "sample_values", "score_intervals",
            "arm_rows", "significant_arms", "figure_segments_compared")
    expected = {"snp6": (1080, 70, 28, 42, 3034, 151200, 93366, 41, 28, 186732),
                "lowpass": (19, 4, 2, 2, 853, 152, 287, 40, 13, 574)}
    for name, values in expected.items():
        assay = original["reports"][name]
        require(tuple(assay[k] for k in keys) == values and assay["sample_values"] == 2 * assay["thresholded_matrix_cells"]
                and assay["maximum_svg_coordinate_error"] <= 5.1e-6, "Original result-table or SVG comparison differs for " + name)
    for name, expected_counts in (("wide", (5, 65, 116)), ("peak", (3, 69, 112)), ("region", (7, 63, 116))):
        c = original["comparisons"][name]
        require((c["overlapping_pairs"], c["unmatched_peaks"], c["shared_gene_rows"]) == expected_counts,
                "Original coordinate overlap or gene comparison differs for " + name)
    native = markers["native"]
    require(markers["source_markers"] == native["markers"] == 1553228 and markers["samples"] == 1080 and
            all(native[k] == 2 * native["markers"] for k in ("coverage_fields_equal", "event_counts_equal", "frequencies_compared",
                                                              "means_compared_including_undefined")) and
            native["maximum_absolute_differences"]["frequency"] == 0 and native["maximum_absolute_differences"]["amplitude"] < 1e-8,
            "Incomplete independent marker-frequency and amplitude checks")
    for group, n in (("Amp", 74776), ("Del", 18590)):
        v = markers["original_published_intervals"][group]
        require(v["interval_rows"] == v["start_frequency_matches"] == v["start_amplitude_matches"] == n and
                v["gscore_differs_from_frequency_times_mean"] > 0,
                "Reported marker scope or distinction from GISTIC significance changed")
    return {"Broad_reports": {k: {field: r[field] for field in keys} for k, r in original["reports"].items()},
            "compared_scopes": original["comparisons"], "marker_profiles": native}


def check_original_figures(record, producer):
    require(record["status"] == "PASS" and record["jar_sha256"] == producer
            and record["source_version"] == "Broad 2016_01_28", "Original curve records are missing")
    for assay, counts in (("snp6", (74776, 18590)), ("lowpass", (199, 88))):
        for direction, n in zip(("amp", "del"), counts):
            r = record[assay][direction]
            expected_variant = 9010 if (assay, direction) == ("snp6", "del") else 0
            require(r["interval_start_q_matches"] == r["interval_rows"] == n and
                    r["filtered_markers"] - r["original_figure_q_matches"] == r["interior_markers_within_interval_vary"] == expected_variant,
                    "Original q-curve discrepancy changed for " + assay + " " + direction)
    return {"snp6_loss_markers": record["snp6"]["del"]["filtered_markers"],
            "snp6_loss_marker_q_values_differing_from_compact_intervals": record["snp6"]["del"]["interior_markers_within_interval_vary"]}


def verified_objects(rows, count):
    require(len(rows) == count and len({r["uri"] for r in rows}) == count, "Reference count or duplicate object changed")
    for r in rows:
        require(r["full_generation_readback_verified"] and r["bytes"] > 0 and len(r["sha256"]) == 64 and
                r["uri"] + "#" + str(r["generation"]) in r["restore"], "Missing complete, restorable source reference")


def check_study_data(study):
    breast = study["studies"]["P042"]
    require((breast["source_rows"], breast["visible_sample_columns"], breast["threshold_cells"]) == (10, 14, 140) and
            breast["native_exit"] == 0 and breast["all_source_matrix_cells_and_binary_high_totals_exact"] and
            breast["all_wide_peak_spans_equal_end_minus_start"] and breast["source_totals_exceed_high_calls_in_excerpt"] > 0,
            "Breast study example or its denominator limitation changed")
    tiles = breast["published_figure"]
    require(tiles["total_tiles"] == 619 and tiles["bin_width_bp"] == 5000000 and
            tiles["intervals_overlapping_visible_amplification"] == 10 and tiles["all_chromosome_boundaries_agree_with_author_hg38"],
            "Breast study figure tile check changed")
    lymph = study["studies"]["P089"]
    require(set(lymph["panels"]) == {"FL", "DHL"} and set(lymph["cross_cohort"]) == {"wide", "peak", "region"},
            "Both lymphoma cohorts and their three locus comparisons are required")
    scored, annotated, figure_vertices, within = 0, 0, 0, 0
    panels = {}
    for name, size in (("FL", 9), ("DHL", 8)):
        r = lymph["panels"][name]
        require(r["original_run_version"] == "2.0.23" and r["original_perl_plotting_table_byte_identical"]
                and r["original_interval_scores"]["all_score_fields_exact"] and
                r["publisher_and_author_values_equal"] == r["source_rows"] * 8,
                "Historical original report and plotting-table check failed for " + name)
        peaks = r["native_original_report"]
        require(peaks["sample_columns"] == size and peaks["unique_peaks"] == peaks["gene_peak_columns"] and
                peaks["all_lesion_coordinates_marker_indices_and_q_values_exact"] and peaks["all_sample_values_and_threshold_cells_exact"]
                and peaks["gene_token_order_exact_per_peak"] and peaks["cohort_summaries_numeric_exact_or_within_1e_12"],
                "Incomplete original tumor-cohort peak or sample agreement")
        n = r["source_types"]["Amp"] + r["source_types"]["Del"]
        scored += n
        annotated += r["source_rows"] - n
        for source in ("publisher", "author"):
            check = r["native_plots"][source]
            require(check["scores"] == check["svg_score_counts_each_track"] == n and check["all_score_fields_exact"]
                    and check["annotations"] == r["source_rows"] - n and check["all_annotation_fields_exact"],
                    "Incomplete published GISTIC plot input")
        for c in r["curve_comparisons"].values():
            f = c["figure_vertices_to_source"]
            require(f["within_0_02_point"] == f["vertices"], "Publisher vertices differ from the source curve")
            figure_vertices += f["vertices"]
            within += c["source_vertices_to_figure"]["within_0_02_point"]
        profile = r["raw_marker_profile"]
        expected_profile = (2201, 1527, 2264) if name == "FL" else (6641, 4158, 6800)
        require((profile["unique_score_interval_endpoints"], profile["frequencies_within_0_000001_of_original_score_track"],
                 profile["source_score_frequency_endpoint_comparisons"]) == expected_profile and
                profile["native_marker_positions_counts_frequencies_and_amplitudes_match_independent_seg_lookup"],
                "Raw segment validation or distinction from fitted GISTIC score frequencies changed")
        panels[name] = {"tumor_profiles": size, "original_version": r["original_run_version"],
                        "raw_marker_positions": expected_profile[0], "original_fitted_frequency_matches": expected_profile[1],
                        "original_fitted_frequency_comparisons": expected_profile[2],
                        "reported_peaks": peaks["unique_peaks"], "reported_score_points": n}
    require((scored, annotated, figure_vertices, within) == (13872, 65, 6381, 13868)
            and all(r["all_pair_ids_coordinates_overlap_lengths_q_differences_and_gene_intersections_exact"] for r in lymph["cross_cohort"].values()),
            "Published figure geometry, off-axis points or cross-cohort interval overlap changed")
    segment = lymph["segments"]
    require(segment["source_rows"] == segment["archived_input_rows"] == 10695 and segment["unique_tumor_profiles"] ==
            segment["complete_profiles_uniquely_matched_by_all_chromosome_start_end_and_marker_counts"] == 17 and
            segment["exact_log2_values_after_profile_match"] == 10694 and segment["maximum_absolute_log2_difference"] == "1E-17",
            "The results of comparing the archived segmentation inputs to the publisher's table have changed")
    return {"P042": {"source_regions": 10, "source_profiles": 14, "source_cells": 140, "figure_tiles": 619,
                     "complete_1364_tumor_analysis_replayed": False},
            "P089": {"panels": panels, "score_points": scored, "annotations": annotated,
                     "source_points_within_pdf_tolerance": within, "all_printed_vertices_matched": figure_vertices,
                     "engine_replayed": False}}


def check_science(build, original, markers, study, references, study_refs):
    proof = check_broad(original, markers)
    proof["original_figures"] = check_original_figures(read("ORIGINAL-FIGURES.json"), build["jar_sha256"])
    proof["studies"] = check_study_data(study)
    extra = read("ORIGINAL-FIGURE-REFERENCES.json")
    for r, expected in ((references, 9), (extra, 2)):
        require(r["status"] == "PASS" and r["release"] == "2016_01_28", "Original Broad reference release changed")
        verified_objects(r["objects"], expected)
    require(set(references["archives"]) == {"results", "aux-inputs", "low-results"} and
            all(v["publisher_md5"] and v["files"] for v in references["archives"].values()), "Original report archive inventory missing")
    require(study_refs["status"] == "PASS", "Study reference verification failed")
    verified_objects(study_refs["new_objects"], 14)
    return proof


def qualify():
    build = read("BUILD.json")
    producer = check_build(build)
    # Require an independent outcome for each published software and study scope before granting one native credit.
    original = read("ORIGINAL-COMPARISON.json")
    markers = read("ORIGINAL-MARKER.json")
    study = read("STUDY-COMPARISON.json")
    for evidence in (original, markers, study):
        require(evidence["status"] == "PASS" and evidence["jar_sha256"] == producer, "Missing science on the released producer")
    require(set(original["reports"]) == {"snp6", "lowpass"} and set(original["comparisons"]) == {"wide", "peak", "region"},
            "Both independent Broad reports and all three coordinate comparisons are required")
    require(set(study["studies"]) == {"P042", "P089"}, "Both study result scopes are required")
    references = read("REFERENCES.json")
    study_refs = read("STUDY-REFERENCES.json")
    require(all((ROOT / DIR / n).is_file() for n in ("PAPERS.md", "WORKFLOW.md")), "Missing the command or study guide")
    # Concrete checked file counts and historical limits are verified against the final published receipts below.
    proof = check_science(build, original, markers, study, references, study_refs)
    return dict(jar_sha256=producer, jar_bytes=build["jar_bytes"], source_commit=build["source_commit"],
                public_commands=COMMANDS, native_commands=COMMANDS, upstream_commands=[],
                unqualified_public_commands=["gistic run"], verified_scopes=proof,
                evidence_sha256={n: sha((ROOT / DIR / n).read_bytes()) for n in EVIDENCE})


def handover(raw):
    heading, intro, *sections = raw.decode().split("\n\n")
    for template, key in (("**{} tool families**", "scoped_families"), ("{} native Java", "native"), ("{} missing labels", "missing_labels")):
        old = template.format(prior.totals()[key])
        require(intro.count(old) == 1, "Missing previous count")
        intro = intro.replace(old, template.format(totals()[key]))
    registry = prior.REGISTRY.removeprefix("docs/literature/")
    old_priority = "**Prioritize GISTIC copy-number results next.**"
    require(intro.count(registry) == 1 and sum(s.startswith(old_priority) for s in sections) == 1,
            "Previous handover changed")
    intro = intro.replace(registry, REGISTRY.removeprefix("docs/literature/"))
    note = DETAIL + " " + ACTION + " [Commands](gistic/WORKFLOW.md) · [Study evidence](gistic/PAPERS.md)"
    return "\n\n".join([heading, intro, note, PRIORITY, *(s for s in sections if not s.startswith(old_priority))]).encode()


def transition(cache):
    before = {path: baseline(path) for path in [*META, SUMS, HANDOVER, prior.REGISTRY]}
    papers, inventory, summary, ledger, registry = [json.loads(before[k]) for k in [*META[:3], META[7], prior.REGISTRY]]
    require(validate(papers, inventory, summary, ledger, registry) == prior.totals(), "Predecessor census changed")
    roles = source_record(cache)["roles"]
    gate = qualify()
    item, = [r for r in inventory if r["id"] == TOOL]
    provider, = [r for r in registry if r["id"] == TOOL]
    require(item["papers"] == sorted(roles) and provider["current_coverage"] == item["implementation_status"] == "missing",
            "Prior gistic labels or family count changed")
    status = "native-subset-validated"
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        role = roles[pid]
        obs, = [r for r in paper["tools"] if r["tool_id"] == TOOL]
        reviewed, = [r for r in ledger["reviews"] if r["tool_id"] == TOOL and r["pmcid"] == paper["pmcid"]]
        for row in (obs, reviewed):
            require(row["evidence_paragraph_sha256"] in {p["sha256"] for p in role["paragraphs"]}, "Original methods anchor changed")
            qualification = dict(record=SOURCE, original_result_comparison=DIR + "ORIGINAL-COMPARISON.json",
                                 marker_profile_comparison=DIR + "ORIGINAL-MARKER.json", study_comparison=DIR + "STUDY-COMPARISON.json")
            if "source_role_qualification" in row:
                qualification["previous_source_review"] = row["source_role_qualification"]
            row.update(use_summary=role["use_summary"], analysis_role=role["analysis_role"], implementation_scope_note=PAPER_NOTES[pid],
                       source_role_qualification=qualification)
    provider.update(current_coverage=status, existing_source=ENTRY, coverage_note=DETAIL)
    item.update(provider, implementation_status=status, implementation_source=ENTRY, implementation_scope=DETAIL, validation_note=ACTION,
                public_commands=COMMANDS, unqualified_public_commands=["gistic run"], public_CLI_available=True, global_CLI_dispatch_available=True,
                current_qualification=SCOPE, source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE,
                new_scoped_integration_credit=1, new_native_family_credit=1, new_upstream_family_credit=0)
    n = totals()
    statuses = Counter(r["implementation_status"] for r in inventory)
    summary.update(current_effective_registry=REGISTRY, gistic_scope=SCOPE, implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"], native=n["native"],
                                                including_existing_adapters=n["scoped_families"] + statuses["existing-adapter"])
    reconciled = reconcile_named_coverage(inventory, registry)
    require(not any(reconciled["provider_fields_corrected"].values()) and validate(papers, inventory, summary, ledger, registry) == n,
            "Coverage reconciliation or new census differs")
    for rows, name, key in ((inventory, META[1], "id"), (registry, prior.REGISTRY, "id"), (ledger["reviews"], META[7], "tool_id")):
        old = json.loads(before[name])
        if name == META[7]:
            old = old["reviews"]
        require([r for r in rows if r[key] != TOOL] == [r for r in old if r[key] != TOOL], "Unrelated catalog row changed: " + name)
    def without_gistic(entries):
        return [dict(p, tools=[r for r in p["tools"] if r["tool_id"] != TOOL]) for p in entries]
    require(without_gistic(papers) == without_gistic(json.loads(before[META[0]])), "Unrelated study record changed")
    gate.update(counts=n, previous_catalog=BASE, source_role_record=SOURCE, previous_status="missing",
                new_native_family_credit=1, new_upstream_family_credit=0, qualified_family_credit=1, new_observations=0,
                status=status, implementation_scope=DETAIL, required_actions=ACTION, paper_notes=PAPER_NOTES)
    after = {k: encode(v) for k, v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers, inventory, summary, ledger, gate, registry])}
    after[HANDOVER] = handover(before[HANDOVER])
    counts = (f"250 papers · 572 named tools · {n['scoped_families']} validated families ({n['native']} native, {n['upstream']} upstream) "
              f"· 2,967 of 2,967 uses reviewed · {n['missing_labels']} missing labels")
    notice = ("GISTIC recurrent copy-number results", counts, DETAIL, ACTION, GUIDE, NOTICE, prior.NOTICE)
    after.update(publish_review_views(before, META, papers, inventory, summary, [(item, roles)], None, notice))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--stage", choices=["source", "qualified"], default="qualified")
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    needed = ["SOURCE-ROLES.json"] if args.stage == "source" else [*EVIDENCE, "PAPERS.md"]
    absent = [n for n in needed if not (ROOT / DIR / n).is_file()]
    if absent:
        parser.exit(3, "SKIP3. Missing public gistic evidence: " + ", ".join(absent) + ". Rerun after validation.\n")
    if args.stage == "source":
        source_record(args.xml_cache)
        print("Checked 250 sources and two applied gistic roles.")
    else:
        before, after = transition(args.xml_cache)
        update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
        print(json.dumps(totals(), sort_keys=True))
