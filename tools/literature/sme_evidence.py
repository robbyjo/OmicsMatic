"""Validate immutable P242 SME build, study, source-package and mask evidence."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DOCS = "docs/literature/sme/"
TOOLS = "tools/literature/sme/"
VERSIONS = ("0.0.1", "0.0.3")
ARCHIVE = "09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36"
SOURCE = {"0.0.1": "b0efbd0e7091e304e73eea1787732281dc57d3bb4ea447fb840fb93ce87386e8",
          "0.0.3": "446d07925ab4b095976ea147df8a3ea073e02147643f3dcdd2d2d23e0c89cc26"}
PAPER = "35ab6372dcbd6d8b49da5fd2ad4cf3a9d81dcc12d4d86f2dee7fcda17bfa519a"
PRIMARY = "dfd9efd45f03187e68a7e8401e5da349cd9983470389e39dee96f6dc6fabc0be"
SUPPLEMENT = "f6dea10db97a09c5146c4489360cd7c70b258012efa4700912a3ca3ea5a061d0"
FIELDS = {"vc", "se", "pve", "p"}


def require(condition, message):
    if not condition:
        raise ValueError("SME evidence: " + message)


def is_sha(value):
    return isinstance(value, str) and bool(re.fullmatch("[0-9a-f]{64}", value))


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def blob(commit, path):
    require(isinstance(commit, str) and re.fullmatch("[0-9a-f]{40}", commit), "full Git commit required")
    return subprocess.check_output(["git", "show", commit + ":" + path], cwd=ROOT)


def small(value, tolerance):
    return isinstance(value, (int, float)) and math.isfinite(value) and 0 <= value <= tolerance


def check_build(build, study):
    code = build["source_commit"]
    sources = build["source_sha256_lf"]
    names = {Path(p).name for p in sources}
    require({"JLinAlgCli.java", "SmeCli.java", "SmeInputs.java", "SmePartnerMask.java", "SmeNativeCli.java",
             "SmeMoments.java", "SmeMaskCli.java", "SmeMaskRegions.java", "SmeOriginalCli.java",
             "SmeNativeCliTest.java", "SmeMaskCliTest.java", "SmeOriginalCliTest.java", "original.R"} <= names,
            "missing packaged source or scientific tests")
    for path, expected in sources.items():
        require(sha(blob(code, path).replace(b"\r\n", b"\n")) == expected, "build source mismatch " + path)
    worker = "src/main/resources/org/jlinalg/cli/sme/original.R"
    require(build["packaged_R_sha256"] == sources[worker] and
            subprocess.run(["git", "merge-base", "--is-ancestor", code, study], cwd=ROOT).returncode == 0,
            "worker or packaged source ancestry")
    groups = build["test_groups"]
    require(all(groups["org.jlinalg.cli." + c] >= n for c, n in
                (("SmeNativeCliTest", 5), ("SmeMaskCliTest", 1), ("SmeOriginalCliTest", 1))) and
            sum(groups.values()) == build["total_tests"] and build["all_project_class_files_in_jar"] > 0 and
            is_sha(build["jar_sha256"]) and build["hosted_actions_used"] is False and
            {"global", "group", "fit", "fit-original", "mask"} <= set(build["packaged_entry_checks"]),
            "incomplete final local package, normal entries or sample alias regression")
    return build["jar_sha256"]


def check_paper(roles, summary, leads):
    p = roles["papers"]["P242"]["primary"]
    require(roles["frozen_papers"] == 250 and roles["direct_uses"] == 1 and set(roles["papers"]) == {"P242"}
            and set(roles["rejected"]) == {"P219"} and len(roles["rejected"]["P219"]["matching_paragraphs"]) == 9
            and (p["doi"], p["paragraph"], p["paragraph_sha256"], p["xml_sha256"]) ==
            ("10.1016/j.ajhg.2025.07.004", 5, PRIMARY, PAPER), "study provenance or acronym disambiguation")
    require(summary["archive_sha256"] == ARCHIVE and summary["summary_file_count"] == len(summary["files"]) == 8 and
            sum(f["counts"]["rows"] for f in summary["files"].values()) == summary["rows_scanned"] == 4349504 and
            (summary["variant_union"], summary["variants_shared_by_all_eight"], summary["hits"]) ==
            (543813, 542813, 11) and summary["genomewide_threshold"] == 5e-8 and
            summary["all_significant_rows_match_the_printed_trait_locus_sets"] is True and
            summary["allele_fields_available"] is False and all(is_sha(f["sha256"]) for f in summary["files"].values()),
            "public aggregate result census")
    rows = leads["rows"]
    discrepancies = [r for r in rows if not r["pve_rounds_to_printed"]]
    require(leads["xml_sha256"] == PAPER and leads["supplement_sha256"] == SUPPLEMENT and
            len(rows) == leads["matches_p"] == 11 and all(r["p_rounds_to_printed"] for r in rows) and
            leads["matches_pve"] == 10 and len(discrepancies) == 1,
            "paper and released P and variance-explained discrepancies")
    row = discrepancies[0]
    require((row["trait"], row["snp"], float(row["printed_pve"]), float(row["released_pve"])) ==
            ("MCH", "rs441460", .008, .00980177091311038), "P242 MCH discrepancy must remain visible")


def check_references(sim, mouse, refs, runtime):
    require((sim["subjects"], sim["variants"], sim["genotype_cells_compared"], sim["fid_matches"],
             sim["fid_iid_matches"]) == (200, 100, 20000, 200, 1) and
            sim["release_sha256"] == ARCHIVE and sim["archived_source_package_sha256"] == SOURCE["0.0.1"],
            "public P242 synthetic data and FID matching")
    require(mouse["measured_animals"] == 1457 and mouse["filtered_markers"]["maf_at_least_0.05"] == 78
            and mouse["genotype_cells_individually_redecoded"] == 1457 * 78 and len(mouse["focal_markers"]) == 10
            and mouse["measured_phenotype"] == "Haem.MCV.resid", "measured nonhuman control")
    files = {f["file"]: f for f in refs["references"]}
    require(len(files) == 4 and {files[n]["sha256"] for n in
            ("supplement-v0.0.2.zip", "supplement.pdf", "PMC12461027.xml")} == {ARCHIVE, SUPPLEMENT, PAPER},
            "original study reference identities")
    for f in files.values():
        require(f["bytes"] > 0 and is_sha(f["sha256"]) and f["complete_generation_readback"] is True
                and str(f["generation"]).isdecimal() and f["uri"] + "#" + str(f["generation"]) in f["restore"],
                "generation-pinned complete reference restore for " + f["file"])
    measured = files["HSmice-QTL-v1.zip"]
    require(measured["original_tar_gzip_sha256"] == mouse["archive_sha256"] and len(measured["members"]) == 5
            and all(is_sha(m["sha256"]) for m in measured["members"]), "measured reference identity")
    archived = runtime["historical_source"]
    newer = runtime["additional_sources"]
    require(archived["member_sha256"] == SOURCE["0.0.1"] and archived["sha256"] == ARCHIVE and
            archived["generation"] == files["supplement-v0.0.2.zip"]["uri"] + "#" +
            str(files["supplement-v0.0.2.zip"]["generation"]) and newer["full_generation_readback"] is True and
            newer["bytes"] > 0 and str(newer["generation"]).isdecimal() and is_sha(newer["sha256"]) and
            any(m["member"] == "packages/smer_0.0.3.tar.gz" and m["sha256"] == SOURCE["0.0.3"]
                for m in newer["members"]), "historical sme and public CRAN smer source identities")


def check_numeric(proof, study):
    require((proof["samples"], proof["variants"], proof["phenotypes_observed"], proof["selected_variants"],
             proof["trace_vectors"]) == (96, 24, 94, 3, 16) and proof["original_archive_sha256"] == SOURCE["0.0.1"]
            and sha(blob(study, TOOLS + "native_reference.R")) == proof["reference_R_sha256"] and
            sha(blob(study, TOOLS + "trace_vectors.cpp")) == proof["trace_exporter_sha256"], "independent moment controls")
    cases = proof["cases"]
    require(len(cases) == 10, "native case count")
    for name in ("all", "gxg", "ld", "both", "empty"):
        for trace in ("exact", "probes"):
            case = cases[name + "-" + trace]
            require(all(is_sha(case[k]) for k in ("results_sha256", "components_sha256")), "native outputs")
            if name == "empty":
                require(case["diagnostic_status"] == ["NO_ACTIVE_PARTNERS"] * 3 and
                        case["active_partners"] == [0] * 3, "empty partner diagnostic")
                continue
            oracles = ["dense_R", "direct_SME_0_0_1"] if trace == "probes" else ["dense_R"]
            require(case["diagnostic_status"] == ["OK"] * 3, "reported fits in " + name)
            for key in oracles:
                require(set(case[key]) == FIELDS and all(r["finite"] == 9 and r["undefined"] == 0 and
                        small(r["max_abs_error"], 1e-10) for r in case[key].values()), "numeric comparison " + key)
    require(cases["both-probes"]["active_partners"] == [4, 5, 5] and cases["both-probes"]["mask_divisors"]
            == [5, 5, 6], "counted focal self before its removal")


def check_mask(mask, original, study):
    cases = mask["mask_cases"]
    wanted = [56, 56, 55, 60, 60, 55, 60]
    require(mask["bim_rows"] == 100 and mask["historical_ukb_rerun"] is False and
            mask["validator_sha256"] == sha(blob(study, TOOLS + "mask_control.py")) and
            set(cases) == {"combined", "equivalent-ids", "functional", "ld-only"} and
            cases["combined"]["effective_partners"] == cases["equivalent-ids"]["effective_partners"] == wanted and
            cases["functional"]["effective_partners"] == [59,59,59,60,60,60,60] and
            cases["ld-only"]["effective_partners"] == [96,96,95,99,99,93,99] and
            all(c["integer_datasets_verified"] == (7 if key == "ld-only" else 14) and
                is_sha(c["mask_sha256"]) and is_sha(c["counts_sha256"]) for key, c in cases.items()),
            "independent HDF5 mask-reader comparison")
    generated = original["generated_p242_mask"]
    require(generated["independently_checked_members"] is True and generated["usable_partners"] == wanted and
            generated["sha256"] == cases["combined"]["mask_sha256"], "actual original consumed identical generated mask")


def check_installer(installer):
    require(set(installer["versions"]) == set(VERSIONS) and installer["negative_controls"] ==
            {"corrupt_source_exit": 1, "preexisting_destination_exit": 1, "partial_library_published": False}
            and sha(blob(installer["installer_source_commit"], TOOLS + "runtime_install.R"))
            == installer["installer_sha256"], "reference installation recovery and pinned driver")
    for version, package in (("0.0.1", "sme"), ("0.0.3", "smer")):
        row = installer["versions"][version]
        require(row["name"] == package and row["installed_versions"][package] == version and
                row["source_sha256"] == SOURCE[version] and row["fresh_namespace_loaded"] is True and
                row["true_comparative_masked_fit"] == "PASS" and row["focal_loci"] == 7 and
                row["both_tables_identical_to_first_install"] is True and
                all(is_sha(row[k]) for k in ("results_sha256", "components_sha256", "original_shared_library_sha256")),
                "independent installation and original masked model " + version)


def check_original(proof, study):
    require(set(proof["versions"]) == set(VERSIONS) and
            proof["reference_driver_sha256"] == sha(blob(study, TOOLS + "runtime_reference.R")),
            "both separately executed original SME versions and original call driver")
    names = {"unmasked", "different-seed", "one-at-time", "include", "ld-only", "both", "p242-mask", "no-partners"}
    for version, run in proof["versions"].items():
        require(set(run["cases"]) == names and run["distinct_seeds_changed_fit"] is True
                and small(run["fixed_seed_chunk_parity"]["max_abs"], 2e-8), "seed/chunk behavior " + version)
        for name, case in run["cases"].items():
            n = 7 if name == "p242-mask" else 6
            for table, rows in (("results.tsv", n), ("components.tsv", 3*n)):
                data = case["compared"][table]
                require(data["rows"] == rows and set(data["fields"]) == FIELDS and
                        all(0 <= v["finite"] <= rows and small(v["max_abs"], 1e-7)
                            for v in data["fields"].values()), "source vs adapter " + version + "/" + name)
            require(is_sha(case["results_sha256"]) and case["compared"]["results.tsv"]["fields"]["p"]["finite"]
                    == (0 if name == "no-partners" else n), "no-result and source-output counts")
        for name, value in {"missing-runtime":3,"wrong-release":3,"unknown-mask-groups":2,"absent-focal-dataset":2,"ambiguous-family-alias":2}.items():
            require(run["recovery"][name] == value, "original setup or input diagnostic " + name)


def check_study(proof, hashes):
    require(proof["historical_sme"] == "0.0.1" and proof["modern_smer"] == "0.0.3"
            and proof["numeric_discrepancies"] == 0 and proof["archived_value_expectations"] == 246
            and proof["historical_source_assertions_passed"] == 10 and proof["tolerance_abs"] == 2e-8
            and proof["tolerance_rel"] == 1e-6 and
            proof["measured_panel_source_sha256"] == hashes[DOCS + "STUDY-MOUSE-PANEL.json"]
            and proof["simulation_panel_source_sha256"] == hashes[DOCS + "STUDY-SIMULATION-PANEL.json"],
            "archived numerical tests and independently measured panel")
    anchors = proof["source_expectations"]
    for setting in ("masked-3", "masked-1"):
        case = anchors[setting]
        example = case["largest_individual_difference"]
        require(case["individual_cells_above_1e_6"] == 30 and small(case["max_absolute"]["se"], 1e-6) and (example["id"], example["component"],
                example["field"]) == ("rs3","gxg","vc") and float(example["reference"]) == .232245 and
                abs(float(example["observed"]) - .0307708293628228) < 1e-12,
                "retain the masked numeric anchor mismatch despite formal upstream test success")
    require(all(anchors[name]["individual_cells_above_1e_6"] == 0 for name in
                ("unmasked-3","unmasked-1","unmasked-one")), "unmasked original numerical anchor match")
    cases = proof["cases"]
    required = {"unmasked-3","masked-3","unmasked-one","unmasked-1","masked-1",
                "all-unmasked","all-masked","all-ld","mouse-unmasked"}
    require(required <= set(cases) and proof["packaged_runs"] == 3*len(cases) and
            proof["direct_source_runs"] == 2*len(cases), "separate direct/packaged executions")
    total_loci = total_cells = 0
    for tag, models in cases.items():
        require(set(models) == {"native", "original001", "original003", "direct_source_versions"}, "model coverage")
        n = models["native"]["summary"]["rows"]
        for model in models.values():
            for table, rows in (("summary", n), ("components", 3*n)):
                checks = model[table]
                require(n > 0 and checks["rows"] == rows and checks["cells"] == 4*rows
                        and set(checks["fields"]) == FIELDS and checks["discrepancies"] == 0 and
                        all(math.isfinite(v) and v >= 0 for v in checks["max_absolute"].values()),
                        "study numerical comparison " + tag + "/" + table)
                total_cells += checks["cells"]
        total_loci += n
    require(total_cells == proof["all_summary_and_component_cells"] and
            proof["summaries"]["mouse-unmasked"]["loci"] == 10 and
            proof["synthetic_masked_vs_unmasked"]["p_differs_above_1e_8"] == 0 and
            proof["synthetic_ld_mask_vs_unmasked"]["p_differs_above_1e_8"] == 100 and
            proof["mask_diagnostics"]["all-ld"]["active_partners_by_locus_count"] == {"89":85,"90":15} and
            proof["mask_diagnostics"]["all-masked"]["active_partners_by_locus_count"] == {"99":100},
            "measured panel and genuine null/active mask effects")
    return total_loci


def verify_evidence(study):
    hashes = {}

    def read(name):
        path = DOCS + name + ".json"
        raw = blob(study, path)
        hashes[path] = sha(raw)
        obj = json.loads(raw)
        require(obj["status"] == "PASS", name + " must pass")
        return obj

    jar = check_build(read("BUILD-FINAL"), study)
    check_paper(read("STUDY-SOURCE-ROLES"), read("STUDY-GENOMEWIDE"), read("STUDY-LEADS"))
    check_references(read("STUDY-SIMULATION-PANEL"), read("STUDY-MOUSE-PANEL"), read("STUDY-REFERENCES"),
                     read("ORIGINAL-REFERENCES"))
    native, mask, original, study_proof = [read(n) for n in
        ("NATIVE-QUALIFICATION", "MASK-QUALIFICATION", "ORIGINAL-QUALIFICATION", "STUDY-QUALIFICATION")]
    require(all(x["jar_sha256"] == jar for x in (native, mask, original, study_proof)),
            "all four scientific qualification lanes must use the packaged build")
    check_numeric(native, study)
    check_mask(mask, original, study)
    check_installer(read("ORIGINAL-INSTALLER"))
    check_original(original, study)
    baseline = read("STUDY-QUALIFICATION-BASELINE")
    replay = study_proof["baseline"]
    require(baseline["jar_sha256"] == replay["jar_sha256"] != jar and replay["all_numeric_tables_byte_identical"]
            is True and replay["numeric_tables"] == 54 and is_sha(replay["ordered_product_digest"]) and
            baseline["cases"] == study_proof["cases"], "corrected FID handling preserves 54 numerical tables")
    variants = check_study(study_proof, hashes)
    return dict(study=study, jar_sha256=jar, evidence_sha256=hashes, paper_reported_version=None,
                historical_ukb_rerun=False, study_variant_results=variants, validated_runtime_versions=list(VERSIONS),
                masked_source_fixture_cells_outside_1e_6_per_setting=30,
                published_summary_rows=4349504, published_significant_rows=11,
                scientific_scope="Sparse marginal epistasis with inclusive and LD-exclusion masks, signed variance "
                "components, and one-sided tests. Source-seeded random traces validated against two original R "
                "packages; exact traces validated against independent dense R. Runs cover P242 synthetic genotypes "
                "and 1,457 observed mice. Audited deposited UK Biobank aggregate results include a retained "
                "discrepancy in printed PVE at MCH rs441460. In two original masked test settings, 30 numeric "
                "anchors each differ from their own executed release despite its formal test passing. Counts include "
                "repeated test settings.")
