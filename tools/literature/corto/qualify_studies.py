"""Verify the two human adrenal cohort replays of P117's unweighted corto scoring operation."""
import argparse
import hashlib
import json
import math
import re
from pathlib import Path

EVIDENCE = (
    "SOURCE-ROLES.json", "JAVA-QUALIFICATION.json", "SCORING-CONTROLS.json",
    "TCGA-COMPARISON.json", "TCGA-PREPARATION.json", "TCGA-REFERENCE-GCS.json",
    "TCGA-SOURCE-LOCK.json", "GTEX-REFERENCES-GCS.json", "GTEX-STUDY.json",
)
RELEASES = ("1.2.2", "1.2.4")
TCGA_SETS = {"Progenitors", "CellCycle", "CholSource", "CholConsum"}
GTEX_SETS = {"CholSource", "CholConsum"}
HISTORICAL = {"Progenitors/CellCycle", "Progenitors/CholConsum", "Progenitors/CholSource",
              "CholConsum/CholSource", "Progenitors/CholScore"}


def require(condition, problem):
    if not condition:
        raise ValueError(problem)


def bounded(value, limit):
    return math.isfinite(value) and 0 <= value <= limit


def verify_reference(name, rec):
    require(re.fullmatch(r"[0-9a-f]{64}", rec["sha256"]) and int(rec["generation"]) > 0
            and rec["bytes"] > 0 and rec["crc32c"], f"Incomplete archival receipt for {name}")
    command = rec.get("restore", rec.get("restore_command", ""))
    require(rec["uri"] + "#" + rec["generation"] in command, f"Unpinned restoration of {name}")


def qualify(docs):
    raw = {name: (docs / name).read_bytes() for name in EVIDENCE}
    d = {name: json.loads(content) for name, content in raw.items()}
    tumors = d["TCGA-COMPARISON.json"]
    preparation = d["TCGA-PREPARATION.json"]
    gtex = d["GTEX-STUDY.json"]
    source = d["TCGA-SOURCE-LOCK.json"]["files"]
    source_archive = d["TCGA-REFERENCE-GCS.json"]["files"]
    refs = d["GTEX-REFERENCES-GCS.json"]["objects"]
    executable = d["JAVA-QUALIFICATION.json"]["executable"]
    controls = d["SCORING-CONTROLS.json"]
    releases = set(RELEASES)

    jar = executable["sha256"]
    require(re.fullmatch(r"[0-9a-f]{64}", jar) and executable["linux_full_readback_sha256"]
            == controls["java_jar_sha256"] == tumors["native_jar_sha256"] == gtex["native"]["jar_sha256"] == jar,
            "The two real studies and the small controls must all use the same qualified JAR")
    require(bounded(controls["maximum_absolute_difference"], controls["absolute_tolerance"]),
            "Original-release scoring controls out of tolerance")
    require("P117" in d["SOURCE-ROLES.json"]["roles"]["corto"], "Missing primary study method review")
    require(set(source) == set(source_archive), "Author-source and GCS lists differ")
    for name, obj in source_archive.items():
        verify_reference(name, obj)
        require(source[name]["sha256"] == obj["sha256"] and source[name]["bytes"] == obj["bytes"]
                and obj["full_generation_readback_verified"], f"Author reference changed: {name}")
    require(len(refs) == len({f["file"] for f in refs}) == 12, "Incomplete GTEx study inputs")
    for obj in refs:
        verify_reference(obj["file"], obj)
        require("generation-qualified" in obj["verification"], f"Missing full-readback evidence for {obj['file']}")
    for sources in (gtex["author_source_sha256"], preparation["source_sha256"]):
        require(all(source[n]["sha256"] == digest for n, digest in sources.items()), "Study source hashes differ")
    for version in RELEASES:
        require(f"corto_{version}.tar.gz" in gtex["author_source_sha256"], f"No original corto {version} archive")
    require(tumors["paper"] == gtex["study"] == "P117", "Cohort attribution changed")
    require(tumors["samples"] == preparation["samples"] == 79 and tumors["features"] == preparation["unique_features"] == 20530,
            "Tumor sample or feature census differs")
    require(tumors["minsize"] == preparation["minsize"] == 2 and tumors["cohort_scale"] and preparation["cohort_scale"]
            and tumors["prepared_input_sha256"] == preparation["prepared_sha256"], "TCGA comparison input differs")
    require(tumors["signatures_in_public_matrix"] == preparation["signature_membership"] and
            set(tumors["signatures_in_public_matrix"]) == TCGA_SETS and tumors["signatures"] == len(TCGA_SETS),
            "TCGA signature census differs")
    require(set(tumors["results"]) == {"xena-log2", "inverse-rsem"}, "A TCGA reconstruction is missing")
    scales = {}
    same_order = set()
    for name, sample in tumors["results"].items():
        require(sample["ordered_samples_identical"] and set(sample["original_releases"]) == releases,
                f"Missing TCGA release or sample alignment for {name}")
        same_order.add(sample["sample_ids_sha256"])
        maxima = {}
        for version, run in sample["original_releases"].items():
            errors = run["per_signature_max_abs_error"]
            require(run["compared_scores"] == 79*4 and set(errors) == TCGA_SETS and
                    all(bounded(err, 1e-10) for err in errors.values()), f"TCGA numerical mismatch in {name}/{version}")
            maxima[version] = max(errors.values())
        listed = sample["published_pearson_comparisons"]
        require(set(listed) == HISTORICAL, f"Missing a published notebook correlation for {name}")
        matches = 0
        for key, row in listed.items():
            expected = preparation["original_figure_correlations"][key]
            require(row["published"] == expected and abs(row["observed"] - expected - row["difference"]) < 1e-15,
                    f"Incorrect historical delta for {name}/{key}")
            digits = len(str(expected).split(".")[1])
            matches += abs(row["difference"]) <= 0.5*10**(-digits)
        require(matches == 0 and not sample["all_five_match_reported_precision"], f"Update historical comparison for {name}")
        scales[name] = {"scores_per_release": 79*4, "maximum_absolute_difference": maxima,
                        "historical_pearson_matches_of_five": matches}
    require(len(same_order) == 1, "TCGA sample order differs across scales")

    cohort = gtex["sample_and_gene_census"]
    require(cohort["samples"] == 274 and cohort["unique_donors"] == 268 and cohort["features"] == 63856
            and sum(cohort["sample_sex"].values()) == 274 and sum(cohort["unique_donor_sex"].values()) == 268,
            "GTEx donor or sample denominators differ")
    require(sum(int(n)*count for n, count in cohort["samples_per_donor"].items()) == 274
            and sum(cohort["samples_per_donor"].values()) == 268, "GTEx donor multiplicity differs")
    require(gtex["native"]["missing_ranks"] == cohort["constant_zero_TPM_rows"]*274 == 2874534
            and cohort["constant_nonzero_TPM_rows"] == 0 and gtex["native"]["unmatched_gene_rows"] == 0,
            "GTEx zero-expression/missing-rank accounting differs")
    values = gtex["score_comparisons_native_vs_original"]
    require(set(values) == releases and gtex["status"] == "passed" and gtex["scores_within_tolerance"],
            "GTEx original-release replay failed")
    for version, sig in values.items():
        require(set(sig) == GTEX_SETS and all(row["scores"] == 274 and row["outside_1e_minus_10_absolute"] == 0
                and bounded(row["max_abs"], 1e-10) for row in sig.values()), f"GTEx score discrepancy in {version}")
    require(len(set(gtex["sha256"]["original_scores_17_significant_digits"].values())) == 1
            and set(gtex["sha256"]["original_scores_17_significant_digits"]) == releases,
            "Original R GTEx score tables changed")
    historic = gtex["historical_display_comparisons"]
    require(set(historic) == releases | {"native"} and gtex["all_historical_display_values_match"]
            and all(len(fields) == 29 and all(row.get("within_printed_bound", row.get("matches_display_precision"))
                    for row in fields.values()) for fields in historic.values()), "Historical GTEx comparison failed")
    return {"paper": "P117", "study_doi": gtex["doi"], "operation": "signature-score --method corto-ssgsea",
            "release_versions": list(RELEASES), "native_and_original_passed": True,
            "complete_tcga_tumors": tumors["samples"], "complete_gtex_samples": cohort["samples"],
            "unique_gtex_donors": cohort["unique_donors"], "qualified_native_jar_sha256": jar,
            "tcga_published_five_correlations_matched": False, "tcga": scales,
            "tcga_historical_limit": tumors["interpretation"], "gtex_scores_per_release": 548,
            "gtex_maximum_absolute_difference": max(row["max_abs"] for sig in values.values() for row in sig.values()),
            "gtex_historical_display_checks_passed_per_calculation": 29,
            "gtex_historical_limit": gtex["individual_historical_scores"],
            "scope": "Cohort-scaled unweighted named gene-set scoring against original corto on both human study inputs. The GTEx analysis uses samples as the statistical units.",
            "evidence_sha256": {name: hashlib.sha256(b).hexdigest() for name, b in raw.items()}}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--docs", type=Path, default=Path(__file__).resolve().parents[3] / "docs/literature/corto")
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--apply", action="store_true", help="Write the combined deterministic receipt")
    mode.add_argument("--verify", action="store_true", help="Compare with the saved receipt (default)")
    args = p.parse_args()
    path = args.docs / "QUALIFICATION.json"
    result = qualify(args.docs)
    encoded = (json.dumps(result, indent=2, ensure_ascii=False) + "\n").encode()
    if args.apply:
        path.write_bytes(encoded)
    elif path.read_bytes() != encoded:
        p.exit(1, "The saved study qualification differs from its source evidence.\n")
    print(f"Verified 79 TCGA tumors and 274 GTEx samples from 268 donors, original corto {'/'.join(RELEASES)}. "
          f"Qualification SHA256 {hashlib.sha256(encoded).hexdigest()}")


if __name__ == "__main__":
    main()
