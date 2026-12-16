"""Compare P133 native assignments, risk sets, survival and model statistics with R."""
import argparse
import csv
import json
import math
from pathlib import Path


def rows(path):
    with path.open(encoding="utf8", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def finite_error(left, right):
    if left in ("NA", "NaN", "") and right in ("NA", "NaN", ""):
        return 0.0
    return abs(float(left) - float(right))


def verify(prepared, native, reference):
    primary = rows(prepared / "independent-survival-input.tsv")
    assignments = {r["sample_id"]: r for r in rows(native / "assignments.tsv")}
    assert len(assignments) == len(primary) == 99
    for r in primary:
        matched = assignments[r["sample_id"]]
        assert (matched["assay"], matched["group"], matched["patient_id"]) == (r["assay"], r["group"], r["patient_id"])
        assert float(matched["expression"]) == float(r["fpkm"])
        assert float(matched["event"]) == float(r["event"])
        assert abs(float(matched["time"]) - float(r["months"])) < 5e-9

    expected = sorted(rows(reference / "r-km.tsv"), key=lambda r: (r["group"], float(r["months"])))
    actual = sorted(rows(native / "curve.tsv"), key=lambda r: (r["stratum"], float(r["time"])))
    assert len(expected) == len(actual) == 95
    errors = {k: [] for k in ("time", "survival", "lower", "upper")}
    for e, a in zip(expected, actual):
        assert e["group"] == a["stratum"]
        for k, rk in (("n_risk", "at_risk"), ("n_event", "deaths"), ("n_censor", "censored")):
            assert int(a[k]) == int(e[rk])
        for k, rk in (("time", "months"), ("survival", "survival"), ("lower", "lower95"), ("upper", "upper95")):
            errors[k].append(finite_error(a[k], e[rk]))
    max_errors = {k: max(v) for k, v in errors.items()}
    assert max_errors["time"] < 5e-9 and max(max_errors[k] for k in ("survival", "lower", "upper")) < 5e-14

    model, = rows(native / "coefficients.tsv")
    test, = rows(native / "test.tsv")
    ref, = rows(reference / "r-summary.tsv")
    tests = {
        "hazard_ratio": float(model["hazard_ratio"]), "lower95": float(model["lower"]), "upper95": float(model["upper"]),
        "logrank_p": float(test["p_value"]), "logrank_chisq": float(test["chisq"]),
        "cox_coef": float(model["estimate"]), "cox_se": float(model["std_error"]),
    }
    assert all(math.isclose(v, float(ref[k]), rel_tol=1e-12, abs_tol=1e-13) for k, v in tests.items())
    assert (round(tests["hazard_ratio"], 1), round(tests["lower95"], 1), round(tests["upper95"], 1),
            round(tests["logrank_p"], 3)) == (2.6, 1.2, 5.5, .012)
    return {"matched_assignments": len(primary), "matched_km_risk_sets": len(actual), "max_curve_errors": max_errors,
            "native": tests, "R": {k: float(ref[k]) for k in tests}, "R_version": ref["r_version"],
            "survival_version": ref["survival_version"], "risk_set_count_agreement": True}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for arg in ("prepared", "native", "r_reference", "result_json"):
        parser.add_argument(arg, type=Path)
    args = parser.parse_args()
    result = verify(args.prepared, args.native, args.r_reference)
    args.result_json.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8")
