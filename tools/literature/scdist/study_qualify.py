"""Verify both P046 class-level comparisons and record the study replay scope."""
import argparse
import hashlib
import json
import re
from pathlib import Path


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def qualify(stage, jar):
    cases = {}
    for condition, cells, plotted_classes in (("sh4", 24078, 2), ("sh7", 16116, 4)):
        path = stage / ("STUDY-" + condition.upper() + "-COMPARISON.json")
        result = json.loads(path.read_bytes())
        plots = result["signed_plot_data"]
        classes = result["published_comparisons"]
        layout = (
            result["status"] == "MEASURED"
            and result["condition"] == condition
            and result["classes"] == len(classes) == len({item["class"] for item in classes}) == 8
            and result["pcs"] == 160
            and result["normalization"]["cells"] == cells
            and len(plots) == 2 * plotted_classes
        )
        if not layout:
            raise ValueError(f"Incomplete public-source comparison for {condition}")
        exact = (
            max(result["direct_adapter_summary_relative_error"],
                result["direct_adapter_PC_relative_error"],
                result["direct_adapter_gene_relative_error"]) < 1e-8
        )
        numerical = (
            result["native_deterministic_summary_relative_error"] < 1e-10
            and result["native_gene_relative_error"] < 1e-10
            and result["max_native_CDF_error"] <= 0.02
            and result["native_null_tests_within_6_MC_SE"]
        )
        rank_agreement = all(
            row["labels_mismatching"] == 0 and row["colors_mismatching"] == 0 and row["value_error"] < 1e-8
            for row in plots.values()
        )
        preparation_log = (stage / (condition + "-normalize.log")).read_text(errors="replace")
        matched = re.search(r"Found (\d+) outliers", preparation_log)
        fit_directory = stage / ("package-" + condition)
        operations = {}
        for operation in ("original", "native"):
            directory = fit_directory / operation
            status = json.loads((directory / "analysis-status.json").read_bytes())
            if status["exit_code"] != 0:
                raise ValueError(f"Failed {condition} {operation}")
            warning_path = directory / "WARNINGS.md"
            warnings = warning_path.read_text().splitlines()[2:] if warning_path.exists() else []
            # Keep program status plus these aggregate diagnostics. Private per-cell details remain in the source logs.
            operations[operation] = dict(status=status["status"], warnings_present=bool(warnings),
                sparse_to_dense_allocation=any("sparse->dense coercion" in text for text in warnings),
                negative_squared_distance_variance_classes=[text.split(":",1)[0] for text in warnings
                    if "estimated variance of the squared distance was negative" in text])
        cases[condition] = dict(
            operations=operations,
            normalization_estimator="sctransform 0.4.3 vst v2, nb_offset with fixed slope and Poisson-gene exclusion" if
                "fixed slope and excluding poisson genes" in preparation_log and "Falling back to native" in preparation_log else None,
            normalization_outliers_excluded_from_regularization=int(matched.group(1)) if matched else None,
            normalization_R_reported_at_least_50_warnings="50 or more warnings" in preparation_log,
            normalization_used_native_sctransform_without_glmGamPoi="Falling back to native" in preparation_log,
            file=path.name, sha256=sha(path), cells=cells, classes=len(classes),
            pc_rows=result["pcs"], signed_gene_rows=result["signed_gene_rows"],
            source_and_adapter_meet_tolerance=exact,
            native_summaries_meet_tolerance=numerical,
            six_source_calls_and_untuned_three_label_sensitivity_within_tolerance=rank_agreement,
            classes_with_replay_median_inside_published_interval=result["classes_with_replay_median_inside_published_interval"],
            published_median_rank_spearman=result["published_median_rank_spearman"],
            median_absolute_published_difference=result["median_absolute_published_difference"],
            maximum_absolute_published_difference=result["maximum_absolute_published_difference"])
    passed = all(v["source_and_adapter_meet_tolerance"] and v["native_summaries_meet_tolerance"]
                 and v["six_source_calls_and_untuned_three_label_sensitivity_within_tolerance"] for v in cases.values())
    return dict(
        status="PASS" if passed else "MEASURED_WITH_DISCREPANCIES", jar_sha256=sha(jar),
        public_study_cells=29379, published_class_comparisons=16, principal_component_rows=320,
        scDist="1.1.5", sctransform="0.4.3", seed_original=1, seed_native=2026,
        posterior_reference_draws=200000, posterior_cdf_tolerance=0.02, p_value_MC_SE_multiplier=6,
        source_adapter_relative_tolerance=1e-8, native_deterministic_relative_tolerance=1e-10,
        cases=cases,
        historical_limits=["The authors released raw integer counts and cell identifiers in supplemental metadata. The starting Seurat object and original model fits were unavailable.",
                           "The original assay-layer layout, Seurat wrapper release and RNG state are unreported. Published medians and intervals are compared descriptively.",
                           "The Extended Data 5c caption and plotted UMAPs disagree. The source verifies six signed distGenes calls. Three labels per tail is an additional software check."])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("stage", "jar", "out"):
        parser.add_argument("--" + arg, type=Path, required=True)
    args = parser.parse_args()
    report = qualify(args.stage, args.jar)
    with args.out.open("x") as handle:
        json.dump(report, handle, indent=2, allow_nan=False)
        handle.write("\n")
