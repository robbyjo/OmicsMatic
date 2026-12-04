"""Verify P032 scores against the published worksheet and, when provided, the packaged CLI."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_scores(path, field):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if reader.fieldnames != ["sample_id", field]:
            raise ValueError(f"Unexpected score table columns in {path}")
        values = [(r["sample_id"], float(r[field])) for r in reader]
    if len(values) != 12 or len({sample for sample, _ in values}) != 12:
        raise ValueError(f"Expected twelve distinct samples in {path}")
    if any(not sample or not math.isfinite(value) for sample, value in values):
        raise ValueError(f"Missing sample identity or nonfinite score in {path}")
    return values


def compare(left, right):
    if [i for i, _ in left] != [i for i, _ in right]:
        raise ValueError("The complete sample order differs")
    residuals = [abs(x - y) for (_, x), (_, y) in zip(left, right)]
    return dict(n=len(residuals), maximum_absolute_error=max(residuals),
                mean_absolute_error=math.fsum(residuals) / len(residuals),
                within_1e_12=sum(d <= 1e-12 for d in residuals),
                within_1e_8=sum(d <= 1e-8 for d in residuals),
                equal_to_nine_decimal_places=sum(round(x, 9) == round(y, 9) for (_, x), (_, y) in zip(left, right)))


def run(source_dir, original_dir, package=None, jar=None):
    published = source_dir / "published-scores.tsv"
    reference = original_dir / "original-gsva.tsv"
    stats = original_dir / "preprocessing.tsv"
    with stats.open(encoding="utf-8", newline="") as handle:
        settings = {row["name"]: row["value"] for row in csv.DictReader(handle, delimiter="\t")}
    expected = {"mode": "historical", "DESeq2": "1.32.0", "SummarizedExperiment": "1.22.0", "samples": "12"}
    source = json.loads((source_dir / "source-summary.json").read_bytes())
    if source["historical_versions"]["GSVA"] != "1.40.1" or any(settings.get(k) != v for k, v in expected.items()):
        raise ValueError("Original scoring versions or cohort differ")
    if sha256(published) != source["selected_sha256"]["published-scores.tsv"]:
        raise ValueError("Published scores differ from the verified workbook extract")
    author = read_scores(published, "published_score")
    direct = read_scores(reference, "up_car")
    record = dict(paper="P032", figure=source["published_figure"], study_doi=source["study_doi"],
                  method="GSVA", historical_versions=source["historical_versions"],
                  historical_R=settings["R"], assay_class="SummarizedExperiment", assay_name="counts",
                  kernel="Poisson", min_size=10, max_size=6000, donors=3, samples=12,
                  signature_members=int(settings["signature_members"]), paper_reported_members=797,
                  expressed_genes=int(settings["expressed_genes"]), signature_in_matrix=int(settings["signature_in_matrix"]),
                  original_vs_published=compare(direct, author))
    files = dict(author_scores=published, direct_scores=reference, signature=original_dir / "signature.gmt",
                 normalized_matrix=original_dir / "expression.tsv", source_metadata=source_dir / "source-summary.json")
    if package is not None:
        table = package / "results" / "scores.tsv"
        packaged = read_scores(table, "up_car")
        record["packaged_vs_published"] = compare(packaged, author)
        record["packaged_vs_original"] = compare(packaged, direct)
        if record["packaged_vs_original"]["within_1e_12"] != 12:
            raise ValueError(f"Package differs from direct original GSVA: {record['packaged_vs_original']}")
        files.update(packaged_scores=table, cli_jar=jar)
    record["sha256"] = {name: sha256(path) for name, path in files.items()}
    return record


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("source", "original", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--package", type=Path, help="Completed OmicsMatic output directory")
    parser.add_argument("--jar", type=Path, help="Exact JAR used for that output")
    args = parser.parse_args()
    if (args.package is None) != (args.jar is None):
        parser.error("Supply --package and --jar together")
    result = run(args.source, args.original, args.package, args.jar)
    with args.out.open("x", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
