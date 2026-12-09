"""Compare seven private source/native count files, full-panel chains and published QC in aggregate."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
from statistics import median

from study_authors import southern


def diagnostics(folder, trim):
    source = folder / "source.mn"
    count = folder / "native-counts" / "counts.mn"
    if source.read_bytes() != count.read_bytes():
        raise ValueError("Source and native M/N evidence differ")
    with source.open() as handle:
        rows = [line.split() for line in handle if not line.startswith("#")]
    if any(len(row) != 625 for row in rows):
        raise ValueError("Expected authentic plus 311 source genomes")
    with (folder / "original-trace.tsv").open() as a, (folder / "native-posterior/trace.tsv").open() as b:
        ra, rb = csv.DictReader(a, delimiter="\t"), csv.DictReader(b, delimiter="\t")
        differences = []
        for x, y in zip(ra, rb, strict=True):
            if x["chain"] != y["chain"] or x["iteration"] != y["iteration"]:
                raise ValueError("Mismatched chain iteration")
            diff = [abs(float(x[k]) - float(y[k])) for k in ["authentic", "log_likelihood"]]
            if not all(map(math.isfinite, diff)):
                raise ValueError("Nonfinite chain comparison")
            differences.append(diff)
    with (folder / "native-posterior/summary.tsv").open() as s:
        fit, = csv.DictReader(s, delimiter="\t")
    if len(differences) != 4000:
        raise ValueError("Expected two full 2,000-iteration chains")
    return {
        "count_rows": len(rows), "draws": len(differences),
        "max_auth_delta": max(d[0] for d in differences),
        "max_loglik_delta": max(d[1] for d in differences),
        "passing": sum(d[0] <= 2e-12 and d[1] <= 1e-6 for d in differences),
        "gelman_upper": float(fit["gelman_upper_95"]), "contamination_map_percent": 100 * float(fit["contamination_map"]),
        "trim": trim
    }


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for key in ["p045", "p071", "aliases", "workbook", "out", "jar", "revision"]:
        p.add_argument("--" + key, type=Path, required=True)
    args = p.parse_args()
    aliases = {r["run_accession"]: r["sample_alias"].lower() for r in json.loads(args.aliases.read_text())}
    _, published = southern(args.workbook)
    results = []
    matched = []
    for folder in sorted(args.p045.glob("*/source.mn")):
        result = diagnostics(folder.parent, 0)
        authors = published[aliases[folder.parent.name]]
        results.append(result)
        if result["gelman_upper"] <= 1.05:
            matched.append(abs(result["contamination_map_percent"] - authors[0]))
    for folder in sorted(args.p071.glob("*/source.mn")):
        results.append(diagnostics(folder.parent, 5))
    if len(results) != 7:
        raise ValueError("Expected six P045 and one P071 input")
    with args.jar.open("rb") as stream:
        jar_sha256 = hashlib.file_digest(stream, "sha256").hexdigest()
    source_commit = args.revision.read_text().strip()
    if source_commit != "46c2b9c9fa82c2507f2b084f0b37d862a0825f4b":
        raise ValueError("Unexpected original release provenance")
    output = {
        "jar_sha256": jar_sha256, "source_commit": source_commit, "upstream_release": "1.0-11",
        "P045_controls_linked_to_published_specimens": sum(r["trim"] == 0 for r in results),
        "P071_unlinked_technical_controls": sum(r["trim"] == 5 for r in results),
        "selected_reads_total": 2000 * len(results), "templates_per_read": 312,
        "source_native_byte_identical_count_files": len(results),
        "informative_rows_in_identical_count_files": sum(r["count_rows"] for r in results),
        "chains_per_control": 2, "iterations_per_chain": 2000, "alpha": 0.1, "seed": 11,
        "draws_compared": sum(r["draws"] for r in results),
        "draws_within_both_tolerances": sum(r["passing"] for r in results),
        "max_absolute_authentic_fraction_difference": max(r["max_auth_delta"] for r in results),
        "max_absolute_log_likelihood_difference": max(r["max_loglik_delta"] for r in results),
        "tolerances": {"authentic_fraction_absolute": 2e-12, "log_likelihood_absolute": 1e-6},
        "controls_with_gelman_upper_at_most_1_05": sum(r["gelman_upper"] <= 1.05 for r in results),
        "matched_P045_controls_with_gelman_upper_at_most_1_05": len(matched),
        "matched_P045_median_absolute_MAP_difference_percentage_points": round(median(matched), 6) if len(matched) >= 3 else None,
        "comparison_rule": "Only P045 has archive-to-workbook specimen identifiers. The bounded MAP comparison requires an upper Gelman diagnostic <=1.05, and its aggregate is shown only for at least three eligible controls."
    }
    args.out.write_text(json.dumps(output, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
