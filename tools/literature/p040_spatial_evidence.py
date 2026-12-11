"""Verify the immutable software, source editions and study results supporting P040's catalog entries."""
import hashlib
import json
import re
import subprocess
from pathlib import Path

from dragen_catalog import raw_git
from paper_role_publication import require

DOC = "docs/literature/p040-spatial/"
TOOLS = "tools/literature/p040-spatial/"
ROOT = Path(__file__).resolve().parents[2]
COMMANDS = {
    "imcrtools": ["distances", "dyads", "neighbors", "graph", "interactions", "neighborhoods"],
    "cytomapper": ["marker-review", "plot-cells", "plot-pixels", "brush-gate"],
}


def scientific_files(commit):
    paths = subprocess.check_output(
        ["git", "ls-tree", "-r", "--name-only", commit, "--", DOC, TOOLS, "src/main", "src/test"],
        cwd=ROOT, text=True, encoding="utf8").splitlines()
    for path in paths:
        name = path.rsplit("/", 1)[-1]
        if path.startswith((DOC, TOOLS)):
            if not (name.startswith("CLEANUP") or name in {"CATALOG-SCOPE.json", "REGISTRY.json", "check_catalog.cjs"}):
                yield path
        elif path.startswith(("src/main/resources/org/jlinalg/imcrtools/", "src/main/resources/org/jlinalg/cytomapper/")):
            yield path
        elif "/org/jlinalg/cli/" in path and (name.startswith(("ImcRtools", "Cytomapper")) or name in {"TissueSpatialIndex.java", "JLinAlgCli.java"}):
            yield path


def verify_evidence(commit):
    require(re.fullmatch(r"[0-9a-f]{40}", commit or "") is not None, "Expected the full scientific commit")
    files = {p: hashlib.sha256(raw_git(commit, p)).hexdigest() for p in scientific_files(commit)}

    def read(stem):
        return json.loads(raw_git(commit, DOC + stem + ".json"))

    run = read("PACKAGED-VALIDATION")
    jar = run["jar_sha256"]

    def packaged(stem):
        report = read(stem)
        require(report["status"] == "PASS" and report["jar_sha256"] == jar, "Different packaged release in " + stem)
        return report

    require(run["status"] == "PASS" and re.fullmatch(r"[0-9a-f]{64}", jar), "Invalid packaged run")
    require(set(run["help"]) == {f"{family} {op}" for family, ops in COMMANDS.items() for op in ops}, "Missing command")
    tests = list(run["tests"].values())
    require(len(tests) == 2 and all(t == dict(tests=4, failures=0, skipped=0, errors=0) for t in tests), "CLI regression tests differ")
    require({k:v["exit_code"] for k,v in run["warning_cases"].items()} ==
            {"missing_cells":3, "invalid_cells":2, "missing_mask":3}, "Missing warning or recovery case")
    for path, digest in run["packaged_resources"].items():
        require(files["src/main/resources/" + path] == digest, "Packaged resource differs from Git: " + path)

    paper = read("STUDY-SOURCES")
    editions = paper["paper_editions"]
    require(paper["doi"] == "10.1038/s41586-026-10954-1" and paper["pmcid"] == "PMC13645638" and
            all(e["methods"] == editions["catalog"]["methods"] for e in editions.values()), "Source edition or method text changed")
    refs = read("STUDY-REFERENCES")
    require(len(refs["objects"]) == 5 and sum(r["bytes"] for r in refs["objects"]) == refs["verified_bytes"] == 2602184886 and
            all(r["full_generation_readback"] and r["uri"]+"#"+r["generation"] in r["restore"] for r in refs["objects"]),
            "A published input lacks complete generation-specific verification")
    source = read("ORIGINAL-SOURCES")
    require(source["reported_imcRtools"] == "0.1.8" and source["version_0_1_8_found"] is False and
            source["reported_cytomapper_version"] is None and
            files[DOC+"ORIGINAL-ENVIRONMENT.lock"] == source["linux_explicit_environment"]["sha256"], "Source or dependency lock changed")

    marker = packaged("MARKER-VALIDATION")
    fields = marker["cases"]
    archive = read("STUDY-MARKER-ARCHIVE")
    require(archive["member_readback"] and marker["field_count"] == len(fields) == 6 and
            set(r["roi"] for r in fields) == set(paper["image_selections"]["Figure1E"] + paper["image_selections"]["ExtendedData1"]) and
            sum(r["objects"] for r in fields) == 15604 and sum(r["object_marker_rows"] for r in fields) == marker["object_marker_rows"] == 624160 and
            sum(r["foreground_pixels"] for r in fields) == marker["measured_foreground_pixels"] == 1380216 and
            all(r["channels"] == 40 and max(r["maximum_absolute_error"].values()) < 4e-18 and
                r["native_measurements_sha256"] == archive["members"][r["roi"]+"/markers.tsv"]["sha256"] for r in fields),
            "Native measurement and retained marker evidence differ")

    fig = packaged("FIG1I-VALIDATION")
    groups = {r["measurement"]:r for r in fig["tests"]}
    require(fig["input_cells"] == fig["roster"]["input_cells"] == paper["published_segmented_cells"] == 870277 and
            fig["roster"]["rois"] == 352 and paper["published_rois"] == 372 and fig["region_values"] == 214 and
            fig["compared_deposited_and_native_outputs_identically"] and set(groups) ==
            {"macrophages_lt15","macrophages_lt30","naive_cd8_dc","non_naive_cd8_dc"}, "Figure 1I cohort differs")
    for name, row in groups.items():
        target, tolerance = float(row["published_p"]), float(row["published_half_step"])
        require(int(row["df_rois"]) == (28 if name == "non_naive_cd8_dc" else 30) and int(row["recurrence_rois"]) == 24 and
                abs(float(row["welch_p"])-target) <= tolerance < abs(float(row["student_p"])-target),
                "Figure 1I contrast or interpretation differs: " + name)
    saved = read("STUDY-ARCHIVE")
    require(saved["member_readback"] and saved["members"]["figure1i-roi-percentages.tsv"]["sha256"] == fig["roi_values_sha256"] and
            saved["members"]["figure1i-group-comparisons.tsv"]["sha256"] == fig["test_table_sha256"], "Figure 1I archive differs")

    cluster = packaged("IMCRTOOLS-FIG1F")
    full = cluster["figure1_full_stage_III_paracortex"]
    sensitivity = cluster["sensitivity_excluding_P025_by_ROI_ID"]
    require(cluster["historical_NB2_area_result_reproduced"] is False and cluster["published_Fig1F"]["p"] == 0.000082 and
            full["matched_cluster_assignments"] == 171085 and sensitivity["matched_cluster_assignments"] == 158315 and
            abs(float(full["NB2"]["default_welch_p"])-0.911177925892501) < 1e-12 and
            abs(float(sensitivity["NB2"]["default_welch_p"])-0.6913475423) < 1e-9, "Figure 1F reconstruction differs")
    brush = packaged("CYTOMAPPER-BRUSH-VALIDATION")
    require(brush["cell_membership_checks"] == 11748 and brush["distinct_region_cells"] == 5860 and
            brush["selected_by_primary_controls"] == 1481 and read("ORIGINAL-IMAGING")["source_gates_recovered"] is False,
            "Explicit gate comparison or historical gate scope changed")
    overlays = packaged("CYTOMAPPER-K10-RECONSTRUCTION")
    require(overlays["source_cells"] == 171085 and sum(r["cells"] for r in overlays["cases"]) == 5860 and
            sum(r["rgb_values"] for r in overlays["cases"]) == 1500000, "Figure 1E reconstructed overlay differs")

    details = verify_original_methods(read, packaged, files)
    return dict(scientific_commit=commit, jar_sha256=jar, files_sha256=files, **details)

def verify_original_methods(read, packaged, files):
    original = read("ORIGINAL-SPATIAL")
    require({r["version"] for r in original["cases"]} == {"1.8.0","1.16.0"} and
            all(r["matched_directed_delaunay_edges"] == 34482 and r["matched_classic_mean_rows"] == 242 and
                r["permutations"] == 1000 and r["rng"] == 221029 and r["significance_scores"] ==
                {"1":17, "-1":42, "0":122, "NA":61} for r in original["cases"]), "Independent upstream control differs")
    imc = read("IMCRTOOLS-VALIDATION")
    require(imc["packaged_jar_sha256"] == read("PACKAGED-VALIDATION")["jar_sha256"] and
            set(imc["two_published_image_command_statuses"]) == set(COMMANDS["imcrtools"]) and
            all(r == dict(status="completed",exit_code=0) for r in imc["two_published_image_command_statuses"].values()),
            "An imcRtools operation did not complete")
    graph = imc["full_study_original_delaunay_graph_comparison"]
    require(graph["cells"] == 870277 and graph["images"] == 352 and graph["matching"] == 5022876 and
            graph["deposited"] == graph["regenerated"] and graph["deposited_only"] == graph["regenerated_only"] == 0,
            "Directed graph differs from the deposited graph")
    native = imc["full_study_native_independent_comparisons"]
    require(native["raw_neighbor_values"] == native["proportion_values"] == 16535263 and native["signed_distance_values"] == 3481108 and
            native["dyad_cells"] == 43864 and native["missing_dyads_promoted"] == 1759 and
            imc["deposited_cell_field_comparisons"] == 12183878 and not imc["deposited_fields_with_differences"],
            "Independent neighbor or deposited cell fields differ")
    full = read("IMCRTOOLS-STUDY-ARCHIVE")
    require(full["all_members_read_back"] and len(full["members"]) == 23, "Missing reconstructed research outputs")
    source = read("COMPANION-TOOLS")
    require(source["source_release"]["revision"] == read("STUDY-SOURCES")["code_revision"] and
            len(source["direct_tools"]) == 8 and all(t["scientific_role"] and t["namespace_source"] and
                all(s["first_line"] <= s["last_line"] and re.fullmatch(r"[0-9a-f]{64}",s["sha256"]) for s in t["source_spans"])
                for t in source["direct_tools"]), "Release-only method lacks traceable source")
    marker_methods = read("MARKER-SUMMARIES")
    means, fits = marker_methods["group_means"], marker_methods["marker_snr"]
    require(marker_methods["status"] == "PASS" and means["grouped_cells"] == 870277 and
            means["celltype_groups"] == 19 and means["type_markers"] == 16 and means["compared"] == 304 and
            means["independent_count_mismatches"] == 0 and means["maximum_absolute_difference"] < 1e-12 and
            fits["compared"] == 40 and fits["seed"] == 220224 and fits["fitted_model_and_class_size_mismatches"] == 0,
            "Standalone marker operations differ from the original models or independent grouped means")
    require(fits["selected_variance_models"] == {"V":38,"E":2} and all(delta == 0 for delta in fits["maximum_absolute_differences"].values()) and
            {r["case"]:int(r["exit_code"]) for r in marker_methods["behavior_checks"]} ==
            {"partial":2,"no-types":2,"no-file":3,"no-package":3,"existing-output":2},
            "Marker fits or failure behavior changed")
    tables = marker_methods["retained_public_aggregate_tables"]
    require({name:row["rows"] for name,row in tables.items()} ==
            {"P040-FIG1-TYPE-MEANS.tsv":304,"P040-FIGS1-MARKER-SNR.tsv":40} and
            all(files[DOC+name] == row["sha256"] for name,row in tables.items()), "Released aggregate measurement tables differ")
    check_panel_controls(read, packaged, files)
    complete_series = DOC + "CYTOMAPPER-VALIDATION.json" in files
    if complete_series:
        check_image_series(read, packaged, files)
    scopes = {
        "imcrtools": ("Native cell distances, dyads and neighbor summaries and original-package Delaunay, permutation "
                     "and clustering commands were tested on the deposited human melanoma data. All 5,022,876 Delaunay "
                     "edges and 12,183,878 cell-field comparisons matched. Direct and packaged clustering agreed. "
                     "The original Figure 1F NB2 p-value remains unreproduced."),
        "cytomapper": ("Native marker measurement matched independent reductions for 624,160 object-marker records. "
                      "The packaged original renderer reproduced source-selected composite, phenotype and distance images "
                      "and the original brush operation on explicit rectangles. Historical manual gate thresholds are unavailable."),
    }
    summary = ("The P040 melanoma analysis recovered all 5,022,876 directed Delaunay edges across 870,277 deposited cells "
               "and reproduced all four Figure 1I comparisons to published precision using Welch tests. "
               "A reconstruction of Figure 1F gave p = 0.911 for neighborhood 2. The workbook reports 0.000082. "
               "Native marker review covered 15,604 segmented cells across 40 channels. Eight additional scientific "
               "packages have line-linked roles in the authors’ released imaging code. Standalone commands run scuttle phenotype means "
               "and mclust expression mixtures. The other six released-code entries document how the authors used those packages.")
    if complete_series:
        scopes["cytomapper"] += " All 417 original notebook rasters matched across the two Figure 1E regions and all 59 Figure 1J regions."
        summary += " All 417 original image panels matched, including every Figure 1J region."
    return dict(qualified_scopes=scopes, summary=summary,
                complete_image_series_in_this_commit=complete_series)


def check_image_series(read, packaged, files):
    images = packaged("CYTOMAPPER-VALIDATION")
    rasters = images["comparisons"]
    pairs = {(r["panel"], r["roi"]) for r in rasters}
    require(images["reference_script_sha256"] == files[TOOLS+"study_cytomapper_full_reference.R"] and
            images["source_figure1_rmd_sha256"] == read("STUDY-SOURCES")["scripts_sha256"]["scripts/Figures/Figure1.Rmd"],
            "The full replay must identify the exact original comparison program and source notebook")
    require(images["figure1e_rois"] == 2 and images["figure1j_rois"] == 59 and
            images["packaged_cli_invocations"] == 9 and images["upstream_plot_calls"] == 415 and
            len(pairs) == len(rasters) == images["raster_comparisons"] == 417 and
            sum(int(r["rgb_values"]) for r in rasters) == images["rgb_values_compared"] == 312750000,
            "Source-selected region, panel or RGB count differs")
    require(all(int(r["width"])*int(r["height"])*3 == int(r["rgb_values"]) and
                re.fullmatch(r"[0-9a-f]{64}", r["sha256"]) for r in rasters), "Invalid raster dimensions or fingerprint")
    source = read("CYTOMAPPER-FULL-FIELD-CHECK")
    total = source["full_study_figure1j_rois"]
    require(source["status"] == "PASS" and len(source["fields"]) == total == source["cohort_projection_completed_fields"] == 9 and
            source["literal_full_spe_completed_fields"] == 59 and
            source["full_study_figure1j_raster_comparisons"] == 7*total and
            source["full_study_figure1j_rgb_values"] == 7*total*750000 and
            source["figure1e_paired"]["rasters"] == 4 and source["figure1e_paired"]["rgb_values"] == 3000000,
            "Full-object source controls do not support the region-scoped replay")
    archived = read("CYTOMAPPER-ARCHIVE")
    require(archived["status"] == "PASS" and archived["source_matched_pngs"] == 417 and
            archived["reconstructed_k10_pngs"] == 2 and archived["original_panel_pdfs"] == 10 and
            archived["user_gate_fields"] == 2 and archived["verified_regular_members"] == 460 and
            re.fullmatch(r"[0-9a-f]{64}", archived["sha256"]), "Private study imaging archive is incomplete")


def check_panel_controls(read, packaged, files):
    control = packaged("CYTOMAPPER-PANEL-CONTROLS")
    rows = control["comparisons"]
    require(control["source_figure_commit"] == read("STUDY-SOURCES")["code_revision"] and
            control["cytomapper"] == "1.22.0" and control["reference_script_sha256"] == files[TOOLS+"study_cytomapper_full_reference.R"] and
            control["raw_array_hasher_sha256"] == files[TOOLS+"cytomapper_raster_hashes.R"] and
            control["packaged_qualification_script_sha256"] == files[TOOLS+"qualify_cytomapper.py"],
            "Panel controls reference different original or packaged software")
    require(control["figure1e_rasters"] == 4 and set(control["figure1e_rois"]) == {"P016_8","P007_9"} and
            control["figure1j_rois"] == len(set(control["figure1j_roi_ids"])) == 22 and control["figure1j_rasters"] == 154 and
            control["mismatches"] == 0 and control["raster_comparisons"] == len(rows) == 158 and
            sum(r["rgb_values"] for r in rows) == control["rgb_values_compared"] == 118500000 and
            len({(r["panel"],r["roi"]) for r in rows}) == len(rows) and
            all(r["identical"] and r["direct_sha256"] == r["packaged_sha256"] and r["width"]*r["height"]*3 == r["rgb_values"] for r in rows),
            "Original-source and packaged panels differ")
    subset = read("CYTOMAPPER-ROI-SUBSET-CONTROL")
    require(subset["status"] == "EXPECTED_DIFFERENCE" and len(subset["fields"]) >= 2 and
            set(subset["changed_panels"]) == {"fig1j-distance","fig1j-overlay"} and
            subset["differ"] + subset["equal"] == subset["comparisons"] == len(subset["rows"]) and
            all(row["equal"] == (row["field_sha256"] == row["full_sha256"]) for row in subset["rows"]),
            "The one-region annotation limitation must remain visible")
