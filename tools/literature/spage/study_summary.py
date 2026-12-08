"""Pool the two complete P009 mouse fit checks without pooling their biological effects."""
import argparse
import json
from pathlib import Path


def summarize(stage):
    profiles = {}
    total = 0
    prediction_error = 0.
    age_error = 0.
    for cell, query_size in (("T-cell", 417), ("OPC", 17911)):
        source = stage / "analysis" / cell / "qualified" / "comparison.json"
        profile = json.loads(source.read_bytes())
        prep = profile["preparation"]
        assert profile["cell_type"] == cell and profile["status"] == "PASS"
        assert (prep["reference_mice"], prep["reference_pseudocells"], prep["query_cells"], prep["missing_genes"]) == (20, 2000, query_size, 225)
        scores = profile["missing_gene_comparison"]
        for operation in ("pinned_numeric_core_vs_native", "pinned_numeric_core_vs_packaged_original", "packaged_original_vs_native"):
            assert scores[operation]["finite_values"] == query_size * 225
            assert scores[operation]["max_abs_difference"] < 1e-11
        for implementation in ("original", "native"):
            assert scores[implementation + "_vs_own_independent_assembly"]["max_abs_difference"] == 0.
            assert profile["held_out_comparisons"]["direct_vs_" + implementation]["max_abs_difference"] < 1e-11
        total += scores["pinned_numeric_core_vs_native"]["values"]
        prediction_error = max(prediction_error, scores["pinned_numeric_core_vs_native"]["max_abs_difference"])
        age_error = max(age_error, scores["native_vs_direct_clock_age_max_abs_months"])
        profiles[cell] = profile
    assert len({v["jar_sha256"] for v in profiles.values()}) == 1
    opc = profiles["OPC"]
    published = opc["reported_old_lps_minus_control"]
    new = opc["old_lps_versus_aging"]["native"]
    result = dict(status="PASS", profiles=profiles, predictions_compared=total,
                  jar_sha256=opc["jar_sha256"], max_abs_native_prediction_difference=prediction_error,
                  max_abs_native_age_difference_months=age_error,
                  published_contrast=dict(effect_months=published[0], interval_months=published[1:]),
                  reconstructed_contrast=new,
                  reconstructed_minus_published_effect_months=new["effect_months"] - published[0],
                  qualification="Separate released aging and LPS mouse datasets were reassembled and smoothed within donor and source. The original combined input and bootstrap random state were unavailable. Original and Java numerical comparisons use identical reconstructed inputs and post-resampling RNG state.")
    (stage / "STUDY-PACKAGE.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", type=Path)
    summarize(parser.parse_args().stage)
