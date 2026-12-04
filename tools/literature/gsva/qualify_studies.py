"""Combine the four public GSVA study records and verify the two original-package replays."""
import argparse
import hashlib
import json
from pathlib import Path

SOURCES = (
    "P020-P165-PUBLISHED-ENDPOINTS.json", "P165-SUPP-TABLE2.tsv", "P020-P165-REFERENCE-GCS.json",
    "P032-SOURCES.json", "P032-HISTORICAL.json", "P032-COMPARISON.json", "P032-REFERENCE-GCS.json",
    "P032-RESULTS-RESTORE.json",
    "P087-STUDY.json", "P087-REFERENCES-GCS.json", "P087-PRIVATE-RESULTS.json", "RUNTIMES.json", "PACKAGE-CONTROLS.json",
)

STUDY_SCOPES = {
    "P020": ("The breast cancer study used paired tumor pathway scores. Published figures give the GR–E2F and "
             "GR–G2M Spearman correlations and the paired GR and PR comparisons. Patient-level expression requires EGA access."),
    "P032": ("The archived analysis passed a variance-stabilized count assay to GSVA 1.40.1 with a Poisson kernel. "
             "The packaged command and original R fit recovered the 797-gene signature and reproduced all 12 published scores to nine decimal places."),
    "P087": ("The archived human liver study used the modern gsvaParam interface. GSVA 2.6.15 was tested on its two "
             "signatures across 67 conditions. The authors did not pin a version or deposit the exact score or row-order tables."),
    "P165": ("The mouse colitis study ran GSVA on SCT-normalized expression with mouse Hallmark sets. Supplementary "
             "Table 2 reports downstream cluster contrasts. Exact reproduction of spot scores requires the authors’ preprocessing, "
             "gene sets, package version and kernel."),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def qualify(directory):
    contents = {n: (directory / n).read_bytes() for n in SOURCES}
    p032 = json.loads(contents["P032-COMPARISON.json"])
    original = json.loads(contents["P032-HISTORICAL.json"])
    p087 = json.loads(contents["P087-STUDY.json"])
    controls = json.loads(contents["PACKAGE-CONTROLS.json"])
    runtime = json.loads(contents["RUNTIMES.json"])["java_frontend"]
    endpoints = json.loads(contents["P020-P165-PUBLISHED-ENDPOINTS.json"])
    mouse = endpoints["P165"]
    require(mouse["table_rows"] == 331 and mouse["table_adjusted_P_at_least_0_05"] == 10 and
            mouse["export_sha256"] == hashlib.sha256(contents["P165-SUPP-TABLE2.tsv"]).hexdigest(),
            "The published mouse colitis contrasts differ")
    x, y = p032["packaged_vs_original"], p032["packaged_vs_published"]
    cohort = p087["numeric_comparison"]
    jar = controls["jar_sha256"]
    require(runtime["jar_sha256"] == runtime["linux_full_jar_sha256"] == jar and len(jar) == 64 and p032["sha256"]["cli_jar"] == p087["packaged_jar_sha256"] == jar,
            "The study and control executables differ")
    require(original["original_vs_published"] == p032["original_vs_published"] and
            p032["historical_versions"]["GSVA"] == "1.40.1" and p032["kernel"] == "Poisson" and
            p032["expressed_genes"] == 22771 and p032["signature_members"] == p032["signature_in_matrix"] == 797 and
            x["n"] == 12 and x["maximum_absolute_error"] == 0 and y["equal_to_nine_decimal_places"] == 12,
            "Incomplete historical GSVA reference comparison")
    require(cohort["conditions"] == 67 and cohort["finite_scores"] == 134 and
            cohort["sample_order_and_signature_labels_identical"] and
            cohort["original_tsv_sha256"] == cohort["packaged_tsv_sha256"] and
            p087["source_attribution"]["paper_gsva_version"] is None and
            "2.6.15" in p087["source_attribution"]["verified_implementation"],
            "Incomplete modern GSVA reference comparison")
    require({c["case"].split("-", 1)[0] for c in controls["controls"]} == {"1.40.1", "2.6.15"} and
            controls["identical_numeric_scores_and_ordered_identifiers"] > 0 and
            controls["diagnostic_controls"]["missing_runtime"]["exit"] == 3,
            "Missing original methods or actionable skip controls")
    return dict(historical_and_modern_originals_verified=True, packaged_jar_sha256=jar,
                P032_source_scores_equal_to_nine_decimal_places=12, P087_original_scores_compared=134,
                P087_historical_version_reported=False, study_scopes=STUDY_SCOPES,
                evidence_sha256={k: hashlib.sha256(b).hexdigest() for k, b in contents.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dir", type=Path, default=Path(__file__).resolve().parents[3] / "docs/literature/gsva")
    parser.add_argument("--apply", action="store_true", help="Write the reproducible study record")
    args = parser.parse_args()
    data = (json.dumps(qualify(args.dir), ensure_ascii=False, indent=2) + "\n").encode()
    dest = args.dir / "QUALIFICATION.json"
    if args.apply:
        dest.write_bytes(data)
    else:
        require(dest.read_bytes() == data, "Saved study qualification differs")
    print(hashlib.sha256(data).hexdigest())
