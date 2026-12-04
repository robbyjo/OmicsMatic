"""Reconstruct and compare the cholesterol score arm of P117's public GTEx notebook."""
import argparse
import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
VERSIONS = ("1.2.2", "1.2.4")
SETS = ("CholSource", "CholConsum")
AUTHOR_FILES = ("Figure_CholesterolGTEx_r.ipynb", "Cholesterol_proliferation.Rmd",
                *(f"corto_{v}.tar.gz" for v in VERSIONS))
# Precision as printed in cells 14, 16 and 19 of the pinned author notebook.
PRINTED = {
    "correlation": "0.6382706", "correlation_t": "13.674", "correlation_df": "272",
    "correlation_p": "<2.2e-16", "correlation_ci.0": "0.5623002", "correlation_ci.1": "0.7035570",
    "lm_coefficients.(Intercept)": "-0.10038", "lm_coefficients.CholConsum": "1.18130",
    "lm_standard_errors.(Intercept)": "0.16767", "lm_standard_errors.CholConsum": "0.08639",
    "lm_t_values.(Intercept)": "-0.599", "lm_t_values.CholConsum": "13.674",
    "lm_p_values.(Intercept)": "0.55", "lm_p_values.CholConsum": "<2e-16",
    "lm_residual_quantiles.0": "-5.5272", "lm_residual_quantiles.1": "-1.8586",
    "lm_residual_quantiles.2": "-0.5553", "lm_residual_quantiles.3": "1.3014",
    "lm_residual_quantiles.4": "10.6217", "lm_residual_sigma": "2.752", "lm_residual_df": "272",
    "lm_r_squared": "0.4074", "lm_adjusted_r_squared": "0.4052", "lm_f.value": "187",
    "lm_f.numdf": "1", "lm_f.dendf": "272", "lm_f_p": "<2.2e-16",
    "wilcoxon_male_vs_female_W": "10162", "wilcoxon_male_vs_female_p": "0.04902",
}


def read(path):
    return json.loads(path.read_text())


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")


def sha256(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def restore(path, record):
    if not path.exists():
        subprocess.run(["gcloud", "storage", "cp", record["uri"] + "#" + record["generation"], str(path)], check=True)
    if path.stat().st_size != record["bytes"] or sha256(path) != record["sha256"]:
        raise ValueError(f"Recovered file differs from its pinned generation: {path}")


def prepare(work, authors, docs):
    orig = work / "originals"
    orig.mkdir(parents=True, exist_ok=True)
    authors.mkdir(parents=True, exist_ok=True)
    for rec in read(docs / "GTEX-REFERENCES-GCS.json")["objects"]:
        restore(orig / rec["file"], rec)
    source = read(docs / "TCGA-REFERENCE-GCS.json")["files"]
    for name in AUTHOR_FILES:
        restore(authors / name, source[name])
    text = (authors / "Cholesterol_proliferation.Rmd").read_text()
    def members(group):
        match = re.search(re.escape(group) + r" = c\(([^)]+)\)", text)
        if not match:
            raise ValueError(f"Could not locate authors' {group} group")
        return re.findall(r'"(\w+)"', match[1])
    source_genes = members("AcetylCoA_to_Lanosterol") + members("Lanosterol_to_Cholesterol")
    consumption = members("Steroidogenesis_and_Redulatory_receptors")
    save(work / "signatures.json", {"CholSource": source_genes + ["LDLR", "SCARB1", "LIPE"],
                                     "CholConsum": [s for s in consumption if s not in ("AGTR1", "MC2R")] + ["SOAT1", "MYLIP"]})
    subprocess.run(["Rscript", "--vanilla", str(ROOT / "gtex_scores.R"), str(work), str(authors)], check=True)


def native(work, jar, dest):
    subprocess.run(["java", "-XX:ActiveProcessorCount=8", "-Xmx3g", "-jar", str(jar),
                    "signature-score", "--method", "corto-ssgsea", "--matrix", str(work / "gtex-adrenal-tpm.tsv.gz"),
                    "--gene-sets", str(work / "adrenal.gmt"), "--min-size", "2", "--out", str(dest)], check=True)


def historical(actual):
    rows = {}
    for field, display in PRINTED.items():
        value = actual
        for component in field.split("."):
            value = value[int(component) if isinstance(value, list) else component]
        row = {"notebook": display, "observed": value}
        if display.startswith("<"):
            row["within_printed_bound"] = value < float(display[1:])
        else:
            delta = value - float(display)
            discrete = field.endswith(("_df", "numdf", "dendf", "_W"))
            digits = len(display.partition(".")[2])
            row.update(difference=delta, matches_display_precision=delta == 0 if discrete else abs(delta) <= 0.5*10**(-digits))
        rows[field] = row
    return rows


def scores(path):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != ["sample_id", *SETS]:
            raise ValueError(f"Unexpected columns: {path}")
        rows = list(reader)
    by_sample = {r["sample_id"]: [float(r[name]) for name in SETS] for r in rows}
    if len(rows) != 274 or len(by_sample) != len(rows):
        raise ValueError(f"Unexpected sample count or duplicate sample ID: {path}")
    return by_sample


def compare(left, right):
    if list(left) != list(right):
        raise ValueError("Sample identities or ordering differ")
    out = {}
    for i, name in enumerate(SETS):
        diffs = [(abs(a[i] - right[s][i]), abs(a[i] - right[s][i]) / max(abs(a[i]), 1e-300)) for s, a in left.items()]
        out[name] = {"scores": len(diffs), "max_abs": max(d[0] for d in diffs), "max_relative": max(d[1] for d in diffs),
                     "outside_1e_minus_10_absolute": sum(d[0] > 1e-10 for d in diffs)}
    return out


def report(work, authors, docs, jar, dest, output):
    ref = {v: work / f"R-original-{v}" for v in VERSIONS}
    subprocess.run(["Rscript", "--vanilla", str(ROOT / "gtex_statistics.R"), str(dest / "scores.tsv"),
                    str(work / "originals/gtex.gtex.ADRENAL_GLAND.MD.gz"), str(work / "native-statistics.json")], check=True)
    n_scores = scores(dest / "scores.tsv")
    values = {v: read(p / "results.json") for v, p in ref.items()}
    values["native"] = read(work / "native-statistics.json")
    historic = {name: historical(r) for name, r in values.items()}
    passing = all(row.get("within_printed_bound", row.get("matches_display_precision"))
                  for arm in historic.values() for row in arm.values())
    diffs = {v: compare(scores(p / "scores-roundtrip.tsv"), n_scores) for v, p in ref.items()}
    upstream = compare(scores(ref[VERSIONS[0]] / "scores-roundtrip.tsv"), scores(ref[VERSIONS[1]] / "scores-roundtrip.tsv"))
    numeric_pass = all(r["outside_1e_minus_10_absolute"] == 0 for a in [*diffs.values(), upstream] for r in a.values())
    src = read(docs / "TCGA-SOURCE-LOCK.json")
    refs = read(docs / "GTEX-REFERENCES-GCS.json")["objects"]
    for rec in refs:
        file = work / "originals" / rec["file"]
        if sha256(file) != rec["sha256"] or file.stat().st_size != rec["bytes"]:
            raise ValueError(f"GTEx input differs from its recovery generation: {file}")
    for name in AUTHOR_FILES:
        if sha256(authors / name) != src["files"][name]["sha256"]:
            raise ValueError(f"Author-bound input changed: {name}")
    manifest = (dest / "manifest.yaml").read_text()
    for filename in ("gtex-adrenal-tpm.tsv.gz", "adrenal.gmt"):
        if sha256(work / filename) not in manifest:
            raise ValueError(f"The native manifest differs from the reconstructed input: {filename}")
    for filename in ("scores.tsv", "coverage.tsv", "unmatched.tsv", "WARNINGS.md"):
        if sha256(dest / filename) not in manifest:
            raise ValueError(f"The native manifest differs from the scored output: {filename}")
    recovery = ["python3 gtex_study.py prepare --work NEW_DIR --authors AUTHOR_DIR --docs docs/literature/corto",
                "python3 gtex_study.py native --work NEW_DIR --jar OMICSMATIC.jar --dest NEW_NATIVE_DIR",
                "python3 gtex_study.py report --work NEW_DIR --authors AUTHOR_DIR --docs docs/literature/corto --jar OMICSMATIC.jar --dest NEW_NATIVE_DIR --output REVIEW.json"]
    result = {
        "study": "P117", "doi": src["metadata"]["study_doi"], "author_deposit": "https://zenodo.org/records/20258071",
        "analysis": "Human adult GTEx adrenal tissue, two cholesterol signatures and unadjusted sample-level models",
        "status": "passed" if passing and numeric_pass else "discrepancies_retained",
        "sample_and_gene_census": read(work / "gt-metadata.json"),
        "gene_recovery": "The GTEx notebook invokes a relative Signatures.rds missing from the Zenodo archive. The shared Rmd gives the two cholesterol definitions. BioMart Ensembl 114 returned the specified symbols; intersection of mapped IDs with the versioned GENCODE v26 expression rows gave exactly the same sets as the GENCODE v26 gene names. LSS has two matching rows and CYP21A2 has six. Other notebook signatures were outside these two models.",
        "source_operations": ["Join each original metadata table to expression columns by GTEx external_id",
                              "recount3::transform_counts default AUC scaling with integer rounding, then recount::getTPM using union exon score",
                              "Retain all 63,856 background rows, apply corto::ssgsea with scale=TRUE and minsize=2, restore sample labels by TPM column order as in notebook cell 8 (zero-based)",
                              "Pearson correlation, ordinary least squares CholSource ~ CholConsum, and two-sided continuity-corrected Wilcoxon comparison of male vs female residuals; individual tissue samples remain the units"],
        "author_reported_versions": "P117 notebook does not pin the versions of its live BioMart lookup or these R packages. Original corto 1.2.2 and 1.2.4 and July 2025-era Bioconductor 3.21 source functions were checked.",
        "source_lockfiles": ["GTEX-REFERENCES-GCS.json", "TCGA-REFERENCE-GCS.json", "TCGA-SOURCE-LOCK.json"],
        "source_files_verified": {"GTEx_BioMart_and_Bioconductor": len(refs), "selected_author_and_corto_files": len(AUTHOR_FILES)},
        "author_source_sha256": {n: sha256(authors / n) for n in AUTHOR_FILES},
        "pinned_bioconductor_sources": {"recount3": {"version":"1.18.0", "commit":"b84a7fc34291bf5e2a9caf68909ce43d249f6550"},
                                        "recount": {"version":"1.34.0", "commit":"d3a87e13af36f63b4f8561c85370e4cbb3511138"}},
        "author_notebook_cell_positions_zero_based": {"select_recount3_dataset": [2, 3], "identifier_mapping": [4, 5],
            "original_and_mapped_group_sizes": 6, "matrix_normalization": 7, "score_and_restore_sample_axis": 8,
            "sex_sample_counts": 12, "lm_summary": 14, "pearson": 16, "wilcoxon": 19},
        "historical_display_comparisons": historic, "all_historical_display_values_match": passing,
        "score_comparisons_native_vs_original": diffs, "original_scores_1_2_2_vs_1_2_4": upstream,
        "score_absolute_tolerance": 1e-10, "scores_within_tolerance": numeric_pass,
        "score_reference_precision": "Original R scores exported with 17 significant decimal digits for binary64 round trips.",
        "individual_historical_scores": "The deposited GTEx notebook reports summary statistics and plots for these models. The complete score comparisons use the regenerated original R results.",
        "native": {"jar_sha256": sha256(jar), "bytes": jar.stat().st_size, "warnings": (dest/"WARNINGS.md").read_text().splitlines(),
                   "missing_ranks": int(re.search(r"^missing_ranks: (\d+)", manifest, re.M)[1]),
                   "coverage": list(csv.DictReader((dest/"coverage.tsv").read_text().splitlines(), delimiter="\t")),
                   "unmatched_gene_rows": sum(1 for _ in (dest/"unmatched.tsv").read_text().splitlines()[1:])},
        "sha256": {"tpm_gzip": sha256(work / "gtex-adrenal-tpm.tsv.gz"), "gmt": sha256(work / "adrenal.gmt"),
                   "native_scores": sha256(dest / "scores.tsv"),
                   "original_scores_17_significant_digits": {v: sha256(p / "scores-roundtrip.tsv") for v, p in ref.items()}},
        "recovery": recovery,
    }
    save(output, result)
    if not passing or not numeric_pass:
        raise SystemExit("Comparisons outside tolerance. Inspect the retained JSON.")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="operation", required=True)
    for op in ("prepare", "native", "report"):
        sp = sub.add_parser(op)
        sp.add_argument("--work", type=Path, required=True)
        if op != "native":
            sp.add_argument("--authors", type=Path, required=True)
            sp.add_argument("--docs", type=Path, required=True)
        if op != "prepare":
            sp.add_argument("--jar", type=Path, required=True)
            sp.add_argument("--dest", type=Path, required=True)
        if op == "report":
            sp.add_argument("--output", type=Path, required=True)
    args = vars(p.parse_args())
    {"prepare": prepare, "native": native, "report": report}[args.pop("operation")](**args)


if __name__ == "__main__":
    main()
