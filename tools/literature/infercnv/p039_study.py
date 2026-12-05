"""Verify both complete-assay fits and retain aggregate study endpoints from the original outputs."""
import argparse
import json
from pathlib import Path

from p039_run import COHORTS, sha


def load(path):
    return json.loads(path.read_bytes())


def require(condition, message):
    if not condition:
        raise ValueError(message)


def assay(work, cohort, jar_sha):
    prepared = load(work / (cohort + "-inputs") / "input-summary.json")
    historical = load(work / "P039-FIGURES.json")["sets"][cohort]
    require(historical["tumour1_lower_displayed_chr6_for_all_margins"], "Published figure direction differs")
    direct = work / (cohort + "-r40-direct")
    package = work / (cohort + "-r40-delivery")
    report_file = work / (cohort + "-r40-comparison.json")
    analysis = load(report_file)
    run = load(work / (package.name + ".execution.json"))
    cmp_run = load(work / (report_file.name + ".execution.json"))
    runtime = load(package / "results/runtime.json")
    require(run["exit_code"] == cmp_run["exit_code"] == 0 and run["phase"] == "packaged"
            and run["jar_sha256"] == jar_sha and run["cohort"] == cmp_run["cohort"] == cohort,
            "Wrong or incomplete study run")
    require(runtime["R"].startswith("R version 4.0.5") and runtime["infercnv"] == "1.3.3"
            and runtime["seed"] == 3241 and set(runtime["reference_groups"]) ==
            set(prepared["cell_counts"]).difference({"tumour-1", "tumour-2"}), "Runtime or references differ")
    supplied = dict(cutoff=0.1, cluster_by_groups=True, denoise=True, HMM=True, num_threads=4, no_plot=True)
    require(runtime["supplied_run_arguments"] == supplied and
            runtime["original_formal_defaults"]["BayesMaxPNormal"] == "0.5", "Reported scientific options differ")
    require(analysis["fitted_cells"] == runtime["fitted_cells"] and analysis["fitted_genes"] == runtime["fitted_genes"]
            and analysis["measured_values"] == analysis["fitted_cells"] * analysis["fitted_genes"]
            and analysis["exact_axis_ids"] and analysis["exact_gene_order"]
            and analysis["exact_reference_and_tumour_membership"], "Fitted cohort, axes or memberships differ")
    products = {}
    for label, root in (("original", direct), ("packaged", package / "results/upstream")):
        for suffix in ("run.final.infercnv_obj", "BayesNetOutput.*/MCMC_inferCNV_obj.rds",
                       "18_HMM_pred.Bayes_Net*.Pnorm_0.5.infercnv_obj"):
            candidates = list(root.glob(suffix))
            require(len(candidates) <= 1, "Unexpected duplicate original product " + suffix)
            if not candidates:
                require(suffix != "run.final.infercnv_obj", "Missing final fitted object")
                products.setdefault(label, {})[suffix] = dict(status="no native file observed")
                continue
            file = candidates[0]
            require(file.stat().st_size > 0, "Empty original product " + str(file))
            products.setdefault(label, {})[file.relative_to(root).as_posix()] = dict(bytes=file.stat().st_size,
                                                                                   sha256=sha(file))
    model_tables = {}
    for name, table in analysis["hmm_comparisons"].items():
        # Per-cell and per-region records remain with the privately retained fits.
        model_tables[name] = {k:v for k,v in table.items() if not k.startswith("chromosome_6_")}
    return dict(source_input_summary_sha256=sha(work / (cohort + "-inputs") / "input-summary.json"),
                direct_vs_packaged_comparison_sha256=sha(report_file), delivery_execution_sha256=sha(work / (package.name + ".execution.json")),
                original_reference_and_posterior_outputs=products, fitted_genes=analysis["fitted_genes"],
                fitted_cells=analysis["fitted_cells"], fitted_matrix_values=analysis["measured_values"],
                removed_cells=analysis["dropped_cells_from_secondary"], exact_axis_ids=analysis["exact_axis_ids"],
                exact_gene_order=analysis["exact_gene_order"], exact_reference_and_tumour_membership=analysis["exact_reference_and_tumour_membership"],
                chromosome6_genes=analysis["chromosome6_genes"], chromosome6_coordinate_span=analysis["chromosome6_fitted_coordinate_span"],
                numerical_compare=analysis["numerical_compare"], tumour_and_normal_chr6_estimates=analysis["fitted_chr6"],
                published_panel=historical["panel"], figure_direction="tumour-1 lower than tumour-2",
                bayesian_posterior=analysis["bayesian_posterior"],
                hmm_tables=model_tables, all_hmm_tables_identical=analysis["all_hmm_tables_identical"])


def assemble(work, jar):
    fingerprint = sha(jar)
    inputs = load(work / "P039-INPUTS.json")
    require(set(inputs["cohorts"]) == set(COHORTS), "Missing reported RNA assay")
    records = {key:assay(work, key, fingerprint) for key in COHORTS}
    return dict(paper="P039", doi=inputs["doi"], public_command="infercnv", upstream_package="1.3.3",
                historical_runtime="R 4.0.5 with historical strings-as-factors configuration, unmodified Broad inferCNV 1.3.3 and JAGS",
                package_sha256=fingerprint, input_qualification="P039-INPUTS.json", reference_generations="P039-REFERENCES-GCS.json",
                figure_qualification="P039-FIGURES.json", qualified_assays=records,
                parameters="Two separate full assays using every released non-tumour label as a reference. Cutoff 0.1, cluster_by_groups=TRUE, denoise=TRUE, HMM=TRUE. Unmodified i6, sample-mode and Bayesian defaults. Four threads per run, seed 3241, original heatmap rendering disabled.",
                historical_comparison="Figures 4d and Extended Data 8f provide display-level chromosome 6 direction. The authors' original fitted matrix, exact gene-order file and per-cell HMM calls were not released with these figures. The secondary counts differ in UMI medians and the multiome has six extra nuclei. Interpret numerical agreement between the two new fits separately from the historical figure comparison.")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    results=assemble(args.work.resolve(strict=True),args.jar.resolve(strict=True))
    with args.out.open("x",encoding="utf-8") as f:
        json.dump(results,f,indent=2,ensure_ascii=False)
        f.write("\n")
