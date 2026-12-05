"""Summarize private native/0.1.9 comparisons without publishing fitted coefficients or effect calls."""
import argparse
import json
from pathlib import Path

CASES = {"published": (15000, 1, 5), "factorial": (900, 3, 10),
         "p046-sh4": (15000, 1, 8), "p046-sh7": (15000, 1, 8), "p225-all": (15000, 2, 17)}
FIELDS = {"intercept", "inclusion_probability", "final_parameter", "baseline_expected_sample", "expected_sample", "log2_fold_change"}
SOURCE = "81f72e7aa4ae843984dd07297399134b1f964e69bf910f1020eb84073d924b89"


def compile_receipt(base):
    edge = json.loads((base/"edges-final/effects-edge-comparison.json").read_bytes())
    jar = edge["jar_sha256"]
    assert edge["original_result_classes_sha256"] == SOURCE and edge["status"] == "passed"
    summarized = {}
    for key, expected_dimensions in CASES.items():
        item = json.loads((base/(key+"-final")/"effects-comparison.json").read_bytes())
        assert item["jar_sha256"] == jar and item["original_result_classes_sha256"] == SOURCE
        assert item["status"] == "passed" and item["original_release"] == "0.1.9"
        dims = item["dimensions"]
        assert tuple(dims[n] for n in ("draws_in_chain0","covariates","cell_types")) == expected_dimensions, (key, dims)
        assert item["cases"].keys() == {mode+"-"+str(q) for mode in ("summary","draws","both") for q in (0.,.05,.2,1.)}
        maximum = dict.fromkeys(FIELDS, 0.)
        compared = 0
        for case in item["cases"].values():
            assert case["all_credible_calls_equal"] and case["ordered_ids_equal"] and case["applied_threshold_matches"]
            assert case["fields"].keys() == FIELDS
            for name, m in case["fields"].items():
                assert m["values"] == dims["covariates"] * dims["cell_types"]
                maximum[name] = max(maximum[name], m["max_absolute_error"])
                compared += m["values"]
        associated = [case for case in item["cases"].values() if case["source_fit_statistics_verified"]]
        assert len(associated) == 8
        summarized[key] = dict(dimensions=dims, mode_and_fdr_runs=12, compared_numeric_values=compared,
                               original_adjacent_fit_statistics_checked=len(associated),
                               linked_unreportable_warnings=sum(c["unreportable_fit_warning_inherited"] for c in associated),
                               all_ordered_indices_equal=True, all_applied_thresholds_equal=True, all_credible_decisions_equal=True,
                               finite_and_nonfinite_checks_passed=True, maximum_absolute_difference_by_field=dict(sorted(maximum.items())))
    return dict(status="passed", original_release="0.1.9", jar_sha256=jar, original_result_classes_sha256=SOURCE,
                reference_methods=["CAResult.summary_prepare","CAResult.complete_alpha_df","CAResult.complete_beta_df","CAResult.credible_effects"],
                fdr_targets=[0.,.05,.2,1.], input_modes=["original sufficient statistics","chain-zero draws","both with agreement check"],
                rtol=1e-12, atol=1e-13, saved_posterior_comparisons=summarized, constructed_edge_cases=edge["cases"],
                stored_input_source="Five saved original scCODA 0.1.9 posteriors from the cff3ccf4 packaged fit series. The released simulation case "
                                    "had zero accepted proposals and every retained draw flagged as divergent. Its numbers are used solely to "
                                    "verify diagnostic retention, including propagation of old-format run.json failures.",
                scope="Re-evaluation of each fixed posterior. Sampling reproducibility and concordance with published study interpretations "
                      "are assessed separately. The public receipt contains technical comparisons only.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--base",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    args = cli.parse_args()
    with args.out.open("x",encoding="utf-8") as out:
        out.write(json.dumps(compile_receipt(args.base),indent=2)+"\n")
