"""Combine three full-cohort CELLEX qualification receipts into a technical report without expression values."""
import argparse
import hashlib
import json
from pathlib import Path

import yaml

from p192_sources import COHORTS


def load(path):
    return json.loads(path.read_text(encoding="utf-8"))


def checked_preparation(directory, cohort):
    source = directory / (cohort + "-summaries")
    original = yaml.safe_load((source / "manifest.yaml").read_text(encoding="utf-8"))
    score = yaml.safe_load((directory / cohort / "manifest.yaml").read_text(encoding="utf-8"))
    if (original.get("operation") != "cellex-prepare" or score.get("operation") != "cellex-score"
            or original.get("analysis_status") != "completed" or score.get("analysis_status") != "completed"
            or original["settings"]["dtype"] != score["dtype"] or score["engine_used"] != "native"):
        raise ValueError(f"{cohort} source and score manifest settings disagree")
    recorded = score["summary_file_sha256"]
    expected = {f"{name}.tsv.gz" for name in ("mean", "mean_null", "variance", "variance_null", "n_nonzero",
                "n_nonzero_null", "n_cells_per_anno", "n_cells_per_anno_null", "overall_mean", "overall_nonzero")}
    if not (expected | {"run.json"}).issubset(recorded):
        raise ValueError(f"{cohort} prepared scores do not identify all ten summary inputs and run settings")
    for name, digest in recorded.items():
        if Path(name).name != name:
            raise ValueError("Unexpected filename in score manifest")
        if hashlib.sha256((source / name).read_bytes()).hexdigest() != digest:
            raise ValueError(f"Scoring input checksum differs for {name}")
    for name in expected | {"run.json"}:
        if original["output_sha256"][name] != recorded[name]:
            raise ValueError(f"Preparation checksum differs for {name}")
    return {"upstream_summaries": len(expected), "all_source_and_score_digests_verified": True,
            "effective_dtype": score["dtype"], "engine": score["engine_used"]}


def report(root, jar_sha):
    keys = {f"{m}.{k}" for m in ("det", "ep", "ges", "nsi") for k in ("esw", "esw_null", "pvals", "esw_s")}
    keys.update(["esmu", "essd"])
    result = {"jar_sha256": jar_sha, "cellex_version": "1.2.2", "rtol": 5e-7, "atol": 1e-8,
              "reference": "Direct CELLEX on complete GEO counts and original CellType annotations, float32, column-major, all defaults",
              "cohorts": {}}
    for engine in ("default", "original", "prepare-score"):
        receipt = load(root / ("final-" + engine) / "agreement.json")
        if receipt["jar_sha256"] != jar_sha or receipt["engine"] != engine or set(receipt["cohorts"]) != set(COHORTS):
            raise ValueError(f"Invalid {engine} run identity or cohort coverage")
        for name, check in receipt["cohorts"].items():
            tables = check["outputs"]
            if (set(tables) != keys or check["relative_tolerance"] != result["rtol"]
                    or check["absolute_tolerance"] != result["atol"] or not all(t["identical_axis_membership"] for t in tables.values())):
                raise ValueError(f"Incomplete or incompatible {name} / {engine} matrices")
            shape = tables["esmu"]["shape"]
            if any(t["shape"] != shape or t["cells"] != shape[0] * shape[1] for t in tables.values()):
                raise ValueError(f"Inconsistent {name} / {engine} output shapes")
            row = result["cohorts"].setdefault(name, {"series": COHORTS[name], "retained_genes": shape[0],
                                                     "cell_types": shape[1], "engines": {}})
            if (row["retained_genes"], row["cell_types"]) != tuple(shape):
                raise ValueError(f"{name} dimensions differ by engine")
            row["engines"][engine] = {
                "outputs": tables,
                "total_cells_compared": sum(t["cells"] for t in tables.values()),
                "outside_tolerance": sum(t["outside_tolerance"] for t in tables.values()),
                "nonfinite_disagreements": sum(t["nonfinite_mask_or_sign_disagreements"] for t in tables.values()),
                "numerically_different": sum(t["cells"] - t["exact_or_matched_nonfinite"] for t in tables.values()),
                "all_axis_orders_match": all(t["identical_axis_order"] for t in tables.values()),
            }
            if engine == "prepare-score":
                row["engines"][engine]["prepared_input_verification"] = checked_preparation(root / ("final-" + engine), name)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("jar_sha256")
    p.add_argument("technical_report", type=Path)
    a = p.parse_args()
    a.technical_report.write_text(json.dumps(report(a.work, a.jar_sha256), indent=2) + "\n", encoding="utf-8")
