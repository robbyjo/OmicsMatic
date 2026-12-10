"""Immutable checks for the P242 univariate MAPIT catalog entry."""
import hashlib
import json
import math
import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOCS = "docs/literature/mvmapit/"
VERSIONS = ("2.0.3", "2.0.4")
REFERENCE_EDITION = {
    "2.0.3": "1028d173ec067a50a4157810b1040c1488cd0eedd699763403e826bebad564a9",
    "2.0.4": "4d274312d24f7df6c45767c61345fd6471c48b44c4fbdeac27857e01102ab1ba",
}
PAPER_XML = "35ab6372dcbd6d8b49da5fd2ad4cf3a9d81dcc12d4d86f2dee7fcda17bfa519a"
PRIMARY = "b42894e05664fc835a6584e0b8927006552bc24e1fe190b8269ef1b3a214c70a"
ARCHIVE = "09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36"
SUPPLEMENT = "f6dea10db97a09c5146c4489360cd7c70b258012efa4700912a3ca3ea5a061d0"


def require(condition, message):
    if not condition:
        raise ValueError("mvMAPIT evidence: " + message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def is_sha(value):
    return isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value) is not None


def git_bytes(commit, path):
    require(isinstance(commit, str) and re.fullmatch("[0-9a-f]{40}", commit),
            "supply a full immutable science commit")
    return subprocess.check_output(["git", "show", commit + ":" + path], cwd=ROOT)


def check_build(build, study):
    code = build["source_commit"]
    require(isinstance(code, str) and re.fullmatch("[0-9a-f]{40}", code), "invalid source commit")
    process = subprocess.run(["git", "merge-base", "--is-ancestor", code, study], cwd=ROOT)
    require(process.returncode == 0, "science commit must include the packaged sources")
    jar = build["jar_sha256"]
    groups = build["test_groups"]
    require(is_sha(jar) and build["all_project_class_files_in_jar"] > 0 and
            build["total_tests"] == sum(groups.values()) and
            groups["org.jlinalg.cli.MvmapitUnivariateCliTest"] >= 5 and
            any("Original" in group and n > 0 for group, n in groups.items()) and
            build["hosted_actions_used"] is False, "native and original local test/build coverage")
    require(set(build["packaged_entry_checks"]) >= {"global", "group", "univariate", "univariate-original"} and
            any("SeakNativeStatisticsTest" in group and n > 0 for group, n in groups.items()),
            "missing packaged command checks or shared Davies regression")
    resource = "src/main/resources/org/jlinalg/cli/mvmapit/original.R"
    require(sha(git_bytes(code, resource)) == build["packaged_R_sha256"], "packaged R worker differs from source")
    sources = build["source_sha256_lf"]
    required = {"MvMapitData.java", "MvMapitMoments.java", "MvMapitMixture.java",
                "MvmapitUnivariateCli.java", "MvmapitOriginalCli.java", "MvmapitCli.java", "JLinAlgCli.java"}
    require(required.issubset({Path(p).name for p in sources}), "missing packaged source hashes")
    for path, expected in sources.items():
        require(sha(git_bytes(code, path).replace(b"\r\n", b"\n")) == expected,
                "packaged source fingerprint changed: " + path)
    return jar


def check_paper(role, inputs, reported, study_refs):
    primary = role["papers"]["P242"]["primary"]
    require(role["frozen_papers"] == 250 and role["direct_uses"] == 1 and
            set(role["xml_text_matches"]) == {"P242"} and set(role["papers"]) == {"P242"} and
            role["reported_tool_version"] is None and role["reported_tool_command"] is None and
            len(role["mentions"]) == 9 and primary["paragraph"] == 30 and
            primary["paragraph_sha256"] == PRIMARY and primary["xml_sha256"] == PAPER_XML and
            primary["doi"] == "10.1016/j.ajhg.2025.07.004", "corpus attribution or version changed")
    require(inputs["samples"] == 200 and inputs["eligible_markers"] == inputs["genotyped_markers"] == 100 and
            inputs["unmatched_FIDs"] == 0 and inputs["phenotype_composite_ids_matching_FAM"] == 1 and
            inputs["allele1_calls_verified_against_two_text_exports"] == 20000 and
            inputs["archive_sha256"] == ARCHIVE and inputs["source_doi"] == "10.5281/zenodo.15733563",
            "author test data and sample matching")
    require(set(inputs["normalized_input_sha256"]) ==
            {"genotypes.tsv", "phenotypes.tsv", "subset.txt", "variants.txt"} and
            all(is_sha(h) for h in inputs["normalized_input_sha256"].values()), "normalized panel identities")
    source_hashes = {"PMC12461027.xml": PAPER_XML, "supplement.pdf": SUPPLEMENT,
                     "supplement-v0.0.2.zip": ARCHIVE}
    refs = study_refs["references"]
    require(len(refs) == len(source_hashes), "published-source restore inventory changed")
    for ref in refs:
        require(source_hashes[ref["file"]] == ref["sha256"] and ref["bytes"] > 0 and
                ref["complete_generation_readback"] is True and str(ref["generation"]).isdecimal() and
                ref["uri"] + "#" + str(ref["generation"]) in ref["restore"], "invalid published-source restore")
    require(reported["pmcid"] == "PMC12461027" and reported["genomewide_tests_are_SME"] is True and
            reported["reported_MAPIT_subsample"] == 10000 and reported["reported_discovery_samples"] == 349411 and
            reported["paper_rows"] == 9 and reported["supplement_S3_rows"] == 2 and
            reported["SME_rounding_matches"] == reported["independently_repeated_S12_rows"] == 11 and
            (reported["MAPIT_below_0_05"], reported["MAPIT_below_5e_8"]) == (3, 0) and
            set(reported["all_sources_sha256"].values()) == set(source_hashes.values()),
            "published selected-locus comparator or full-cohort SME scope changed")
    rows = reported["rows"]
    require(len(rows) == len({(r["trait"], r["snp"]) for r in rows}) == 11 and
            all(float(r["S12_MAPIT"]) == float(r["mapit_reported"]) and r["published_SME_rounding_agrees"]
                for r in rows) and sum(float(r["mapit_reported"]) < .05 for r in rows) == 3,
            "published results must match the independent supplemental transcription")


def check_runtime(proof, refs, jar):
    require(refs["full_generation_readback"] is True and str(refs["generation"]).isdecimal() and
            refs["object"] + "#" + str(refs["generation"]) in refs["restore"] and is_sha(refs["sha256"]),
            "immutable original source restore")
    members = {r["version"]: r["sha256"] for r in refs["members"]
               if r["archive_path"].startswith("packages/mvMAPIT_")}
    require(members == REFERENCE_EDITION, "original CRAN source editions")
    require(proof["jar_sha256"] == jar and proof["sample_count"] == 40 and
            proof["polymorphic_background"] == 19 and proof["inserted_constant_variants"] == 1 and
            set(proof["versions"]) == set(VERSIONS), "original reference panel and tested releases")
    positive = {"normal", "ordered", "davies", "hybrid", "normal-subset", "normal-covariate",
                "davies-subset", "hybrid-subset"}
    for version in VERSIONS:
        run = proof["versions"][version]
        cases = run["cases"]
        require(run["wrong_release_exit"] == 3 and run["permuted_samples_identical"] is True and
                run["focal_keeps_full_background"] is True, "ordered samples, background or wrong-release skip")
        for name in positive:
            case = cases[name]
            errors = case["max_abs_differences"]
            require(case["packaged_exit"] == case["original_exit"] == 0 and case["rows"] == 20 and
                    case["reported"] == (19 if name in {"normal", "ordered", "davies", "hybrid"} else 3) and is_sha(case["results_sha256"]) and
                    set(errors) == ({"p", "PVE"} if version == "2.0.3" else {"p", "PVE", "VC", "SE"}) and
                    all(math.isfinite(e) and 0 <= e <= 2e-8 for e in errors.values()),
                    "public original numerical comparison " + version + "/" + name)
        for name in ("constant-phenotype", "singular", "all-selected-constant"):
            require(cases[name]["packaged_exit"] == 2, "missing diagnostic " + version + "/" + name)
        require(cases["singular"]["original_exit"] != 0 and
                cases["constant-phenotype"]["original_finite_p_count"] > 0,
                "record upstream constant-phenotype artifacts and singular-design failure")


def check_installer_and_native(installer, proof, independent, jar, study):
    require(installer["negative_controls"] == {"corrupt_source_sha256": 1, "existing_library": 1,
            "partial_library_published": False} and set(installer["versions"]) == set(VERSIONS),
            "original install guard coverage changed")
    installer_path = "tools/literature/mvmapit/runtime_install.R"
    require(sha(git_bytes(installer["installer_commit"], installer_path)) == installer["installer_sha256"] and
            sha(git_bytes(study, "tools/literature/mvmapit/runtime_reference.R")) == proof["oracle_sha256"],
            "installer and independent R oracle must match their evidence")
    require(independent["jar_sha256"] == jar, "native positive controls ran on another package")
    expected = {"normal", "davies", "hybrid", "normal-subset", "normal-covariate", "davies-subset", "hybrid-subset"}
    require(set(independent["cases"]) == expected, "native/direct runtime coverage")
    for version in VERSIONS:
        release = installer["versions"][version]
        require(release["source_sha256"] == REFERENCE_EDITION[version] and release["fresh_namespace"] == "PASS"
                and release["identical_to_first_install"] is True and is_sha(release["independent_normal_fit_sha256"]),
                "fresh exact-release installation and independent fit")
        for name, records in independent["cases"].items():
            require(set(records) == set(VERSIONS), "missing direct runtime control")
            for field in ("p_value", "pve"):
                comp = records[version][field]
                require(comp["finite_pairs"] == (19 if name in {"normal", "davies", "hybrid"} else 3) and
                        0 <= comp["maximum_absolute_error"] <= 1e-8, "native comparison " + version + "/" + name)


def check_panel(panel, jar, input_sha):
    require(panel["jar_sha256"] == jar, "study did not qualify this final package")
    require(panel["nonfinite_variant_fields"] == 0 and panel["published_UKB_MAPIT_recomputed"] is False and
            panel["source_releases"] == list(VERSIONS) and panel["input_receipt_sha256"] == input_sha and
            panel["tolerance"] == dict(p_value=2e-6, moments=1e-9, original=1e-11) and
            panel["default_identical_to_normal"] == dict(plain=True, adjusted=True, **{"focal-adjusted": True}),
            "public simulation scope or prespecified numeric acceptance changed")
    cases = panel["cases"]
    # Distinct case counts include the default-vs-explicit-normal control.
    checks = 0
    for cohort, size in (("plain", 100), ("adjusted", 100), ("focal-adjusted", 6)):
        for mode in ("default", "normal", "hybrid", "davies"):
            case = cases[cohort + "-" + mode]
            require(case["markers"] == size and case["source_background_markers"] == 100 and
                    case["covariates"] == (0 if cohort == "plain" else 4) and
                    case["pass"] is True and case["nominal_identity_all_engines"] is True, "focal coverage changed for " + cohort + "/" + mode)
            for field, tol in (("native_original_max_abs_p", 2e-6), ("native_original_max_abs_pve", 1e-9),
                               ("original_adapter_max_abs_p", 1e-11), ("release_max_abs_p", 1e-11),
                               ("original_adapter_max_abs_pve", 1e-11), ("release_max_abs_pve", 1e-11)):
                value = case[field]
                require(math.isfinite(value) and 0 <= value <= tol, "study comparator outside tolerance: " + field)
            if mode in ("default", "normal"):
                for field in ("native_original_204_max_abs_interaction_variance", "native_original_204_max_abs_normal_se"):
                    require(0 <= case[field] <= 1e-9, "original/Java variance component or SE discrepancy")
            require(all(is_sha(h) for h in case["output_sha256"].values()) and len(case["output_sha256"]) == 5,
                    "independent original and packaged result hashes")
            checks += size
    require(len(cases) == 12 and cases["plain-default"]["n_nominal"] == 10 and
            cases["plain-hybrid"]["n_nominal"] == 4, "hybrid screening and recalibration controls")
    targeted = panel["rs56_targeted"]
    full = cases["adjusted-davies"]["rs56"]
    native = targeted["by_engine"]["native"]
    require(targeted["passed"] is True and 0 <= targeted["native_direct_max_abs_p"] <= 2e-6 and
            full["native"]["status"] == native["status"] == "DAVIES_EIGENSOLVER_RETRY" and
            float(full["native"]["p_value"]) == float(native["p_value"]) and
            abs(float(native["p_value"]) - 0.327881104857098) <= 2e-6 and
            abs(float(native["pve"]) + 0.0534442886973597) < 1e-9 and
            all(is_sha(r["sha256"]) for r in targeted["by_engine"].values()),
            "corrected repeated-eigenvalue test on rs56 in both panel and focal selection")
    return checks


def verify_evidence(study):
    hashes = {}

    def read(name, require_pass=True):
        path = DOCS + name
        raw = git_bytes(study, path)
        hashes[path] = sha(raw)
        result = json.loads(raw)
        if require_pass:
            require(result["status"] == "PASS", "missing PASS in " + name)
        return result

    build = read("BUILD-FINAL.json")
    jar = check_build(build, study)
    check_paper(read("STUDY-SOURCE-ROLES.json"), read("STUDY-INPUTS.json"),
                read("STUDY-REPORTED.json"), read("STUDY-REFERENCES.json"))
    original = read("ORIGINAL-QUALIFICATION.json")
    check_runtime(original, read("ORIGINAL-REFERENCES.json"), jar)
    check_installer_and_native(read("ORIGINAL-INSTALLER.json"), original, read("ORIGINAL-NATIVE.json"), jar, study)
    baseline = read("STUDY-QUALIFICATION-BASELINE.json", require_pass=False)
    failure, = baseline["cases"]["adjusted-davies"]["nonfinite_results"]
    require(baseline["status"] == "REVIEW" and baseline["jar_sha256"] != jar and
            baseline["nonfinite_variant_fields"] == 1 and failure["variant"] == "rs56" and
            failure["field"] == "p_value" and failure["status"]["native"] == "EIGENDECOMPOSITION_FAILED",
            "preserve pre-correction numerical boundary independently from successful final validation")
    checks = check_panel(read("STUDY-QUALIFICATION.json"), jar, hashes[DOCS + "STUDY-INPUTS.json"])
    return dict(study=study, jar_sha256=jar, evidence_sha256=hashes, paper_reported_version=None,
                historical_ukb_rerun=False, study_variant_results=checks, validated_runtime_versions=list(VERSIONS),
                scientific_scope="Univariate marginal epistasis on the authors' 200-person simulated software panel; "
                    "normal, Davies and hybrid tests with 100 background variants. Counts include repeated test settings. "
                    "The UK Biobank comparator was author-reported for a random 10,000-person subset at selected loci. "
                    "The deposited genome-wide values are from SME.",
                study_unique_variants=100, published_MAPIT_comparator_rows=11)
