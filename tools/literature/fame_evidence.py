"""Provenance and numerical admission checks for the paper-pinned P242 FAME implementation."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DOCS = "docs/literature/fame/"
TOOLS = "tools/literature/fame/"
HIST = "cfdd03f241400ff9dc045370540204013d65fb99"
TAG = "ff9398e6f9d339479ceeeb73e9935f36d2c0fb45"
VERSIONS = {"cfdd03f": HIST, "1.0.0": TAG}
PAPER = "35ab6372dcbd6d8b49da5fd2ad4cf3a9d81dcc12d4d86f2dee7fcda17bfa519a"
SUPP = "f6dea10db97a09c5146c4489360cd7c70b258012efa4700912a3ca3ea5a061d0"
ARCHIVE = "09fa64d25c2a52fe1cc1267b6bb0ec9370a9f692b7a150c2bec6b78d9036cb36"
MEMBER = "b595f6721505aa22f541d06131bc3cc7807989e6f16345d5bd6e8c48e4e99f0c"


def require(ok, message):
    if not ok:
        raise ValueError("FAME evidence: " + message)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def digest(value):
    return isinstance(value, str) and bool(re.fullmatch("[0-9a-f]{64}", value))


def bound(number, limit):
    return math.isfinite(number) and 0 <= number <= limit


def read_blob(pin, path):
    require(isinstance(pin,str) and re.fullmatch("[0-9a-f]{40}",pin), "full immutable evidence commit required")
    return subprocess.check_output(["git","show",pin + ":" + path],cwd=ROOT)


def check_build(report, pin):
    code = report["source_commit"]
    entries = report["source_sha256_lf"]
    names = {Path(p).name for p in entries}
    required = {"FameNativeCli.java","FameMoments.java","FameInputs.java","FameOriginalCli.java",
                "FameAnnotationsCli.java","FameCli.java","JLinAlgCli.java",
                "FameNativeCliTest.java","FameOriginalCliTest.java","FameAnnotationsCliTest.java"}
    require(required <= names, "missing compiled sources or tests")
    for path, expected in entries.items():
        require(sha(read_blob(code,path).replace(b"\r\n",b"\n")) == expected, "packaged source " + path)
    require(subprocess.run(["git","merge-base","--is-ancestor",code,pin],cwd=ROOT).returncode == 0 and
            report["all_project_class_files_in_jar"] > 0 and report["hosted_actions_used"] is False and
            report["total_tests"] == sum(report["test_groups"].values()) and
            report["test_groups"]["org.jlinalg.cli.FameNativeCliTest"] >= 4 and
            {"global","group","fit","fit-original","annotations"} <= set(report["packaged_entry_checks"]) and
            digest(report["jar_sha256"]), "local packaged verification")
    return report["jar_sha256"]


def check_paper(role, reported):
    p = role["papers"]["P242"]["primary"]
    require(role["frozen_papers"] == 250 and role["direct_uses"] == 1 and set(role["papers"]) == {"P242"}
            and set(role["rejected"]) == {"P033","P197"} and role["study_software_commit"] == HIST
            and p["doi"] == "10.1016/j.ajhg.2025.07.004" and p["paragraph"] == 30 and
            p["paragraph_sha256"] == "b42894e05664fc835a6584e0b8927006552bc24e1fe190b8269ef1b3a214c70a" and
            p["xml_sha256"] == reported["xml_sha256"] == PAPER, "paper attribution and homonyms")
    require(reported["pdf_sha256"] == SUPP and reported["archive_sha256"] == ARCHIVE and
            reported["embedded_source_sha256"] == MEMBER and reported["real_table"] == "S12" and
            (reported["UKB_discovery_samples"],reported["UKB_markers"]) == (349411,543813) and
            len(reported["genomewide_summary_csvs"]) == 8 and
            reported["calibrated_simulation_replicates"] == reported["simulated_random_vectors"] == 100 and
            [c["samples"] for c in reported["null_calibration"]] == [20000,50000,100000],
            "published simulation and cohort scope")
    rows = reported["reported_selected_rows"]
    finite = [float(r["fame_p"]) for r in rows if r["fame_p"] is not None]
    missing = [(r["trait"],r["snp"]) for r in rows if r["fame_p"] is None]
    require(len(rows) == 11 and len(finite) == reported["finite"] == 10 and
            missing == [("MCV","rs9276")] and reported["missing"] == 1 and
            min(finite) == float(reported["min_finite_p"]) == 1.49e-7 and reported["p_below_5e_8"] == 0,
            "preserve selected published P values and the unreported MCV comparison")


def check_sources(refs, original, installer):
    by_file = {r["file"]:r for r in refs["references"]}
    require(len(by_file) == refs["existing_generations_reused"] == 4 and refs["new_objects"] == 0 and
            sum(r["bytes"] for r in by_file.values()) == refs["exact_full_readback_bytes"] == 140991950 and
            by_file["supplement-v0.0.2.zip"]["sha256"] == ARCHIVE and by_file["PMC12461027.xml"]["sha256"] == PAPER
            and by_file["supplement.pdf"]["sha256"] == SUPP, "reference census and fingerprints")
    for r in by_file.values():
        require(r["complete_generation_readback"] is True and digest(r["sha256"]) and str(r["generation"]).isdecimal()
                and r["uri"] + "#" + str(r["generation"]) in r["restore"], "reference restore " + r["file"])
    hist, tag = original["historical"], original["version_1_0_0"]
    archive = by_file["supplement-v0.0.2.zip"]
    require(hist["sha256"] == ARCHIVE and hist["member_sha256"] == refs["embedded_fame_release"]["sha256"] == MEMBER and
            hist["gcs"] == archive["uri"] + "#" + str(archive["generation"]) and hist["source_commit"] == HIST and
            tag["source_commit"] == TAG and tag["sha256"] == tag["full_generation_readback_sha256"] and
            digest(tag["sha256"]) and re.search(r"#\d+$",tag["gcs"]), "two exact original distributions")
    equal = original["source_comparison"]
    require(all(equal[k] is True for k in ("all_three_identical","include_tree_identical","cmake_target_identical"))
            and set(equal["translation_units"]) == {"src/FAME.cpp","src/genotype.cpp","src/storage.cpp"} and
            equal["project_license"] == "MIT", "edition/implementation disambiguation")
    require(sha(read_blob(installer["installer_git_commit"], TOOLS+"runtime_install.py")) == installer["installer_sha256"]
            and set(installer["modes"]) == set(VERSIONS), "upstream installer identity")
    for edition, src in VERSIONS.items():
        m = installer["modes"][edition]
        require(m["source_commit"] == src and m["input_sha256"] == (MEMBER if edition == "cfdd03f" else tag["sha256"])
                and digest(m["binary_sha256"]) and len(m["authored_single_bin_smoke"]) == 3,
                "original build and genuine smoke case " + edition)


def check_runtime(r, src, installer, clock):
    require(r["original_source_sha256"] == src["source_comparison"]["fame_cpp_sha256"] and
            r["clock"]["epoch"] == 946684800 and r["clock"]["only_process"] == "GENIE_GxG" and
            r["clock"]["library_sha256"] == clock["library_sha256"] and r["ordinary_wall_clock_finite_components"] == 3,
            "original ordinary and controlled clock runs")
    names = {"single","multi","multi-other-bin","last-marker","shuffled-phenotypes","covariates","focal-fixed-missing"}
    require(len(r["controls"]) == 14 and set(r["runtimes"]) == set(VERSIONS), "two original edition suites")
    for edition in VERSIONS:
        rec = r["runtimes"][edition]
        require(rec["source_commit"] == VERSIONS[edition] and rec["sha256"] == installer["modes"][edition]["binary_sha256"],
                "compiled runtime identity " + edition)
        for name in names:
            c = r["controls"][edition+"-"+name]
            require(c["components"] in (3,4) and c["raw_byte_identical"] is True and digest(c["raw_sha256"]) and
                    c == r["controls"]["cfdd03f-"+name], "upstream, adapter, and edition consistency: " + name)
    bad = r["negative"]
    require(bad["upstream_zero_exit_nonfinite"] == dict(original_exit=0,cli_exit=2,retained_raw=True) and
            all(bad[k]["cli_exit"] == 3 and bad[k]["actionable_setup"] for k in ("missing_runtime","mismatched_source_receipt"))
            and r["unverified_source_run"] == dict(exit=0,source_warning=True,binary_sha256_preserved=True),
            "restore instructions, provenance disclosure and nonfinite original data")


def check_preparation(a,panels,pin):
    sim = panels["panels"]["simulation"]
    require(a["upstream_commit"] == HIST and sha(read_blob(pin,TOOLS+"annotation_control.py")) == a["validator_sha256"]
            and set(a["cases"]) == {"single-keyed","single-default","multi-keyed"}, "authored annotation control")
    for name, c in a["cases"].items():
        expected = sim["annotations"]["two" if name.startswith("multi") else "one"]
        require(c["rows"] == 100 and c["byte_identical"] is True and c["annotations_sha256"] == expected["sha256"]
                and c["bin_counts"] == expected["counts"] and c["annotations_sha256"] == a["input_sha256"][c["source"]], "annotation row order, bins and bytes: " + name)


def check_native(r,pin):
    require((r["samples"],r["observed_phenotypes"],r["background_variants"]) == (96,94,24) and
            r["controlled_clock_seed"] == 946684800 and r["original_random_vectors"] == 24 and
            r["source_commit"] == HIST and r["numerical_oracle_sha256"] == sha(read_blob(pin,TOOLS+"native_reference.R")),
            "independent variance-component oracle and declared probe configuration")
    require(len(r["cases"]) == 10, "numerical case census")
    for name in ("one","inside","outside","adjusted","adjusted-fixed"):
        for mode in ("probes","exact"):
            c = r["cases"][name+"-"+mode]
            rows = 3 if name == "one" else 5
            require(c["rows"] == rows and digest(c["native_sha256"]) and digest(c["dense_R_sha256"]), "component table")
            comparisons = [("native_dense_R",2e-8)]
            if mode == "probes":
                comparisons.append(("native_original",5.1e-6))
                require(digest(c["original_sha256"]), "original signed VC/SE table")
            for oracle, tolerance in comparisons:
                require(set(c[oracle]) == {"vc","se"} and all(v["finite"] == rows and v["undefined"] == 0
                        and bound(v["max_abs"],tolerance) for v in c[oracle].values()),
                        "numeric component comparison " + name + "/" + mode + "/" + oracle)


def check_study(plan, result, table):
    require((plan["panels"]["simulation"]["samples"],plan["panels"]["simulation"]["variants"]) == (200,100)
            and (plan["panels"]["mouse"]["samples"],plan["panels"]["mouse"]["variants"]) == (1457,78)
            and len(plan["identical_study_example_files"]) == 4 and plan["fame_archive_sha256"] == MEMBER and
            result["stage_source"] == HIST, "source-supplied simulation and independently measured mouse trait")
    require(result["direct_fixed_clock"] == result["packaged_native"] == result["packaged_original"] ==
            result["byte_identical_original_outputs"] == plan["case_count"] == len(plan["cases"]) == 154 and
            len(result["direct_ordinary_clock_rows"]) == 3 and result["component_rows"] == 503 and
            result["counts"]["cells"] == 1006 and result["discrepancies"] == 0 and not result["first_discrepancies"]
            and sha(table) == result["component_table_sha256"], "all source, adapter and native study comparisons")
    require(result["counts"]["within_printed_rounding"] == 1006 and result["counts"]["negative_estimates"] == 67 and
            {k: (x["cases"],x["focal_identities"]) for k,x in result["panels"].items()} ==
            {"simulation": (123,100), "mouse": (31,10)}, "case-specific fits and signed variance estimates")
    different = result["measured_and_simulated_second_seed"]
    require(set(different) == {"simulation","mouse"} and all(
            math.isclose(x["second_gxg_variance"] - x["first_gxg_variance"], x["signed_change"], abs_tol=1e-12)
            and abs(x["signed_change"]) > 1e-6 for x in different.values()), "seed dependence on both panels")
    examples = result["archived_example_replays"]
    require(len(examples) == 2 and sorted(len(x["archived"]) for x in examples.values()) == [3,4] and
            all(x["max_abs_difference"] > .05 and "seed" in x["reason"] for x in examples.values()),
            "preserve discrepancies in author examples with unrecorded stochastic seeds")
    by_name = {c["name"]: c for c in plan["cases"]}
    seen = {}
    contents = list(csv.DictReader(io.StringIO(table.decode("utf-8")),delimiter="\t"))
    require(len(contents) == 503, "component table row census")
    for r in contents:
        case = by_name[r["case"]]
        require(r["variant"] == case["variant"] and r["panel"] == case["panel"] and int(r["index"]) == case["index"]
                and int(r["gxg_bin"]) == case["gxg_bin"] and int(r["probes"]) == case["random_vectors"] and
                int(r["seed"]) == case["seed"], "individual result provenance " + case["name"])
        seen.setdefault(r["case"], []).append(r["component"])
        for f in ("vc","se"):
            text = r["original_"+f]
            expected = math.nan if text == "NA" else float(text)
            literal = r["native_"+f]
            value = math.nan if literal == "NA" else float(literal)
            if math.isnan(expected) and math.isnan(value):
                continue
            require(math.isfinite(expected) and math.isfinite(value), "original/native undefined status mismatch")
            # C++ defaultfloat prints six significant digits and omits trailing zeros.
            radius = .5 * 10**(math.floor(math.log10(abs(expected)))-5) if expected else 0
            require(abs(value-expected) <= radius+2e-15*(1+abs(expected)), "source displayed precision: " + case["name"])
    require(set(seen) == set(by_name), "case identity coverage")
    for name, components in seen.items():
        k = 1 if by_name[name]["annotation"] == "one" else 2
        require(components == ["additive_"+str(i) for i in range(k)]+["gxg","error"], "full component order")


def verify_evidence(study):
    hashes = {}
    def get(path):
        raw = read_blob(study,path)
        hashes[path] = sha(raw)
        return raw
    def read(name):
        item = json.loads(get(DOCS+name+".json"))
        require(item["status"] == "PASS", name + " did not pass")
        return item
    jar = check_build(read("BUILD-FINAL"), study)
    check_paper(read("STUDY-SOURCE-ROLES"), read("STUDY-REPORTED"))
    refs, original, installer = read("STUDY-REFERENCES"),read("ORIGINAL-REFERENCES"),read("ORIGINAL-INSTALLER")
    check_sources(refs,original,installer)
    panels = read("STUDY-PANELS")
    a,n,r,p = [read(v) for v in ("ANNOTATION-QUALIFICATION","NATIVE-QUALIFICATION","ORIGINAL-QUALIFICATION","STUDY-QUALIFICATION")]
    require(all(v["jar_sha256"] == jar for v in (a,n,r,p)), "all scientific suites must bind the same packaged build")
    check_preparation(a,panels,study)
    check_native(n,study)
    check_runtime(r,original,installer,refs["study_only_clock"])
    check_study(panels,p,get(DOCS+"STUDY-COMPONENTS.tsv"))
    return dict(study=study, jar_sha256=jar, evidence_sha256=hashes, paper_reported_commit=HIST,
                historical_ukb_rerun=False, study_variant_results=p["packaged_native"],
                validated_runtime_versions=list(VERSIONS), study_component_rows=p["component_rows"],
                scientific_scope="Annotation-partitioned focal marginal epistasis, signed variance components and "
                    "analytic standard errors. Native exact moments, source-matched Gaussian projections and the "
                    "original runtime were qualified on simulation and measured mouse genotypes. Table S12 reports "
                    "ten finite FAME P values and one missing value in the UK Biobank comparison; its individual-level "
                    "fits were not rerun. The archived genomewide summaries belong to SME.")
