"""Verify the P062 MAGIC software and empirical qualification from immutable Git objects."""
import json
from pathlib import Path
import subprocess

from scdist_evidence import blobs, sha, valid_sha, within

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/magic/"
TOOLS = "tools/literature/magic/"
UPSTREAM = "136169cf46e862a37ed02ef45515a733dd4af56f"
JAR = "84e4fd8aa5134f99753e6ef21cf0949ea4ccc86db1c0fd99e733f0730e2d2b99"
VERSION_SHA = "fc94f72e4021ea383417332ae0708c3b1a9e051c304f71add3b322564f8d0502"
ROLE_SHA = "fdf34b81ceb66604bbc42478f2d06eb90c29805d1215bf9ec6862d0afe7f7af9"
VERSION = {"magic-impute": "3.0.0", "graphtools": "2.1.0", "numpy": "2.0.2", "pandas": "2.2.3",
           "scipy": "1.15.2", "scikit-learn": "1.6.1"}
RECEIPTS = ("BUILD", "NATIVE-QUALIFICATION", "ORIGINAL-QUALIFICATION", "ORIGINAL-INSTALLER",
            "ORIGINAL-REFERENCES", "STUDY-COMPARISON", "STUDY-REFERENCES", "STUDY-ROLES")
SCRIPTS = ("check_build.py", "native_pbmc.R", "native_qualify.py", "native_reference.py", "runtime_install.py",
           "runtime_qualify.py", "study_compare.py", "study_references.py", "study_roles.py")


def require(condition, description):
    if not condition:
        raise ValueError("Incomplete MAGIC evidence: " + description)


def check_build(study, build):
    src = build["source_commit"]
    require(src == "5a9e962adbbaac7da6ec3d820aa46e91a0b2d3c7", "source commit of the final distribution")
    subprocess.run(["git", "merge-base", "--is-ancestor", src, study], cwd=ROOT, check=True)
    require(build["jar_sha256"] == JAR and build["jar_bytes"] == 255928392 and build["unknown_operation_exit"] == 2,
            "validated distribution and unknown-operation status")
    names = {"MagicCli", "MagicDiffusionGraph", "MagicNativeCli", "MagicNativeInput", "MagicOriginalCli",
             "MagicViolinCli", "JLinAlgCli"}
    tests = {"org.jlinalg.cli.Magic" + name + "Test": count for name, count in
             (("NativeCli", 4), ("OriginalCli", 3), ("ViolinCli", 2))}
    expected = {"src/main/java/org/jlinalg/cli/" + name + ".java" for name in names}
    expected.update("src/test/java/" + name.replace(".", "/") + ".java" for name in tests)
    expected.add("src/main/resources/org/jlinalg/cli/magic/original.py")
    require(set(build["source_blob_sha256"]) == expected and build["test_groups"] == tests and
            build["total_tests"] == sum(tests.values()), "packaged sources and focused test suites")
    classes = build["packaged_class_sha256"]
    require(all(valid_sha(digest) for digest in classes.values()) and
            {"org/jlinalg/cli/" + name + ".class" for name in names} <= classes.keys(), "tested Java class bytes")
    helps = {("--help",), ("magic", "--help")} | {("magic", name, "--help") for name in
                                                 ("impute", "impute-original", "violin")}
    require(set(map(tuple, build["help_commands"])) == helps, "three public entry points")
    code, _ = blobs(src, expected)
    current, _ = blobs(study, expected - {"src/main/java/org/jlinalg/cli/JLinAlgCli.java"})
    require({k: sha(v) for k, v in code.items()} == build["source_blob_sha256"] and
            all(code[k] == v for k, v in current.items()), "build and study source Git objects")


def check_sources(records):
    roles = records["STUDY-ROLES"]
    matches = roles["matched_articles"]
    require(roles["papers_scanned"] == 250 and roles["confirmed_package_uses"] == ["P062"] and
            {name: row["classification"] for name, row in matches.items()} ==
            {"P062": "reported package use", "P055": "method citation only", "P150": "glycemic trait consortium"},
            "250-paper attribution and other occurrences")
    paper = matches["P062"]
    require((paper["pmcid"], paper["doi"], paper["package"], paper["version"]) ==
            ("PMC13668712", "10.1038/s41586-026-10964-z", "magic-impute", "3.0.0") and
            (paper["version_evidence"]["paragraph"], paper["version_evidence"]["sha256"]) == (41, VERSION_SHA) and
            (paper["use_evidence"]["paragraph"], paper["use_evidence"]["sha256"]) == (43, ROLE_SHA),
            "named version and use in distinct methods paragraphs")
    refs = records["ORIGINAL-REFERENCES"]
    require(refs["release"] == "3.0.0" and refs["source_commit"] == UPSTREAM and
            refs["wheel_count"] == len(refs["wheels"]) == 50 and all(valid_sha(w["sha256"]) for w in refs["wheels"]),
            "pinned 3.0.0 software and 50 wheels")
    data = records["STUDY-REFERENCES"]
    require((data["paper"], data["doi"], data["geo"]) == ("P062", paper["doi"], "GSE292137"), "GEO attribution")
    objects = refs["objects"] + data["files"]
    require(len(refs["objects"]) == 3 and len(data["files"]) == 6 and
            len({o["uri"] for o in objects}) == 9, "three software and six matrix input objects")
    for o in objects:
        generation = str(o["generation"])
        require(o.get("full_readback", o.get("complete_generation_readback")) is True and generation.isdecimal() and
                o["uri"]+"#"+generation in o["restore"] and o["bytes"] > 0 and valid_sha(o["sha256"]),
                "content-verified restore generation " + generation)
    require({r["accession"] for r in data["files"]} == {"GSM8850985","GSM8850986"} and
            all("genotype: WT" in r["characteristics"] for r in data["files"]), "two wild-type depositions")


def check_native(n, refs):
    require(n["jar_sha256"] == JAR and n["source_commit"] == UPSTREAM and
            n["graphtools_commit"] == "785c0c10a3cbfb8a845b94bede8cc387a44e96c1" and
            all(n["versions"][k] == v for k, v in VERSION.items()) and n["numba_available"] and
            n["source_sha256"]["release_example"] == refs["source_data"]["test_data.csv"]["sha256"],
            "native package and authentic direct oracle")
    cases = n["cases"]
    base = {"pbmc-default","pbmc-pca","pbmc-approx","pbmc-short","pbmc-keyed","pbmc-binary","pbmc-float64",
            "edge-ties","edge-threshold","example-default","example-large-cap"}
    graph = {"edge-ties","pbmc-keyed","pbmc-default","example-default","example-large-cap"}
    ties = {"edge-ties","example-default","example-large-cap"}
    require(set(cases) == base | {name+"-graph" for name in graph} and
            sum(c["imputed_values"] for c in cases.values()) == n["total_output_values"] == 505032 and
            sum(c["expected_edges"] for c in cases.values()) == n["total_graph_entries"] == 274788,
            "sixteen complete numerical comparisons")
    for name, c in cases.items():
        require(c["passed"] and 0 < c["imputed_values"] == c["cells"]*c["output_genes"] and
                within(c["max_abs_row_sum_error"],0,1e-12), name+" normalized graph")
        if name != "pbmc-approx":
            require(within(c["original_operator_oracle_error"],0,1e-11), name+" independent diffusion")
        if name in ties:
            require(c["disposition"] == "reported_neighbor_tie" and c["native_warned_at_cutoff"] and
                    not c["numerical_match"] and c["extra_edges"]+c["missing_edges"] > 0 and
                    c["max_abs_imputation_error"] > 0, name+" explicit individual-cell differences")
            if name.startswith("example"):
                grouped = c["profile_equivalence"]
                require((grouped["coincident_cells"],grouped["unique_profiles"],grouped["extra_profile_edges"],
                         grouped["missing_profile_edges"]) == (20,490,0,0) and
                        within(grouped["max_abs_kernel_per_possible_edge"],0,1e-7),
                        name+" equivalent measured profiles")
        else:
            require(c["numerical_match"] and c["extra_edges"] == c["missing_edges"] == 0 and
                    within(c["max_abs_affinity_error"],0,1e-7) and within(c["max_abs_transition_error"],0,1e-7)
                    and within(c["max_abs_imputation_error"],0,1e-6), name+" scientific comparison")
        if name.endswith("-graph"):
            require(within(c["max_abs_imputation_error"],0,1e-12), name+" supplied upstream graph")
    approx = cases["pbmc-approx"]
    require(approx["original_negative_values"] == approx["native_negative_values"] == 1059 and
            cases["pbmc-short"]["output_genes"] == 3, "inverse PCA and short exact output")


def check_original(d, refs, script):
    require(d["jar_sha256"] == JAR and d["python"] == "3.10.0" and d["source_release"] == "3.0.0" and
            all(d["package_versions"][k] == v for k,v in VERSION.items()) and
            d["source_archive_sha256"] == refs["objects"][0]["sha256"] and
            d["public_hmle_sha256"] == refs["source_data"]["HMLE_TGFb_day_8_10.csv.gz"]["sha256"] and
            d["direct_script_sha256"] == sha(script), "authenticated runtime and expression controls")
    require(set(d["cases"]) == {"release-default","hmle-graph","pca-exact","pca-approximate","selected-approximate",
                                "auto","no-decay","sparse-h5ad-layer"}, "eight original cases")
    for name,c in d["cases"].items():
        require(c["ordered_ids"] and c["entries"] == c["cells"]*c["genes"] > 0 and c["directed_edges"] > 0 and
                all(within(c[key],0,1e-9) for key in ("direct_expression_max_abs","affinity_max_abs","transition_max_abs")),
                name+" package/reference agreement")
    require(sum(c["entries"] for c in d["cases"].values()) == 227140 and
            sum(c["directed_edges"] for c in d["cases"].values()) == 39680 and
            d["cases"]["sparse-h5ad-layer"]["scanpy_1_10_4_max_abs"] == 0 and
            d["package_versions"]["scanpy"] == "1.10.4" and d["package_versions"]["scprep"] == "1.1.0",
            "all original expression and graph values plus Scanpy sparse input check")
    bounds = d["boundaries"]
    require(set(bounds) == {"duplicate-cells","nonfinite","absent-genes","absent-layer","invalid-t","no-python"} and
            all(c["exit"] == (3 if name == "no-python" else 2) and c["diagnostic"] and not c["partial_matrix"]
                for name,c in bounds.items()), "six error and skip controls")


def check_installer(study, d, payload, reference):
    src = d["installer_commit"]
    subprocess.run(["git", "merge-base", "--is-ancestor", src, study], cwd=ROOT, check=True)
    original, _ = blobs(src,[TOOLS+"runtime_install.py"])
    require(d["release"] == "3.0.0" and d["wheel_count"] == 50 and
            d["installer_sha256"] == sha(payload) == sha(original[TOOLS+"runtime_install.py"]) and
            d["references_sha256"] == sha(reference), "installer source and verified reference manifest")
    expected = VERSION | {"scprep":"1.1.0","scanpy":"1.10.4","matplotlib":"3.9.2"}
    require(d["versions"]["python"] == "3.10.0" and d["versions"]["versions"] == expected,
            "restored interpreter and nine packages")
    require(d["setup"] == {name:True for name in ("offline_bundle_with_archived_interpreter",
            "pypi_with_existing_interpreter","pip_check_passed_both","restored_expression_bit_identical")} and
            set(d["rejected_before_prefix_creation"]) == {"wrong wheel bundle SHA-256","wrong interpreter SHA-256",
                                                          "wrong reference manifest SHA-256"},
            "both restoration routes and all three data integrity guards")
    control = d["raw_reference_control"]
    require(control["shape"] == [500,3] and control["magic"] == "3.0.0" and len(control["genes"]) == 3 and
            control["expression_le_f64_sha256"] == "b3bdf8279de3cd6d94ec494d80a2dd7d928a805f43e1f653cd49ca27892aee3b" and
            control["raw_api_probes"]["only_unknown_features"]["returned_shape"] == [500,0],
            "bit-identical three-gene control and original empty gene selection")


def check_study(d):
    require(d["jar_sha256"] == JAR and d["paper"] == "P062" and len(d["output_genes"]) == 6 and
            d["graph_features"] == 134 and d["balanced_cells"] == 1024 and
            "Historical plot inputs and settings are unavailable" in d["scope"], "public scientific comparison scope")
    libraries = {"GSM8850985":15434,"GSM8850986":7783}
    require(set(d["cases"]) == set(libraries) | {"balanced"}, "complete library and balanced subsets")
    for library,count in (libraries | {"balanced":1024}).items():
        c = d["cases"][library]
        require(c["jar_sha256"] == JAR and c["cells"] == count and c["features"] == 134 and
                set(c["reported_genes"]) == set(d["output_genes"]) and c["graph_edges"] >= count and
                within(c["direct_vs_three_multiplications_max_abs"],0,1e-9) and
                c["impute-original"]["entries"] == count*6 and c["impute-original"]["max_abs"] == 0,
                library+" independent operator and packaged original")
        if library in libraries:
            require(d["sources"][library]["cells"] == count and d["sources"][library]["source_features"] == 32285,
                    "full library "+library)
    b = d["cases"]["balanced"]
    require(b["impute"]["entries"] == 6144 and within(b["impute"]["max_abs"],0,5e-8), "balanced native result")
    for name in ("impute","impute-original"):
        v = b[name]["violin"]
        require((v["gene"],v["library_groups"],v["checked_cell_values"]) == ("Ppia",2,1024), "labeled violin "+name)


def verify_evidence(study):
    paths = [DOC+name+".json" for name in RECEIPTS] + [TOOLS+f for f in SCRIPTS]
    paths += [DOC+p for p in ("PAPERS.md","README.md","NATIVE.md","ORIGINAL.md")]
    data, ids = blobs(study, paths)
    fixed = {"ORIGINAL-REFERENCES": "13b5cd97dba13aefdd10acf1d7133f65cd0e83e2c17c264b64088c7e50428f94",
             "STUDY-REFERENCES": "05ff120d7ef9b172aa511013e827645142f4ff9732a9f524cfa0b334177d7b38",
             "STUDY-ROLES": "3b1db25beb1d2408a215967df5881f73eec16c15825ca1be1d8b285f63931d3f"}
    require(all(sha(data[DOC+p+".json"]) == digest for p, digest in fixed.items()), "frozen source and reference records")
    docs = {name: json.loads(data[DOC+name+".json"]) for name in RECEIPTS}
    require(all(v["status"] == "PASS" for v in docs.values()), "scientific qualification statuses")
    check_build(study, docs["BUILD"])
    check_sources(docs)
    refs = docs["ORIGINAL-REFERENCES"]
    native = docs["NATIVE-QUALIFICATION"]
    check_native(native, refs)
    check_original(docs["ORIGINAL-QUALIFICATION"], refs, data[TOOLS+"runtime_qualify.py"])
    check_installer(study, docs["ORIGINAL-INSTALLER"], data[TOOLS+"runtime_install.py"],
                    data[DOC+"ORIGINAL-REFERENCES.json"])
    check_study(docs["STUDY-COMPARISON"])
    return dict(status="PASS", study=study, jar_sha256=JAR, evidence_sha256={p: sha(v) for p,v in data.items()},
                evidence_git_blobs=ids, paper_reported_version="3.0.0", validated_runtime_versions=["3.0.0"],
                reviewed_study_role=docs["STUDY-ROLES"]["matched_articles"]["P062"]["role"],
                original_study_violin_reproduced=False, study_cells=23217, study_original_entries=139302,
                study_native_entries=6144, native_control_cases=len(native["cases"]), native_cases_matching_numerical_tolerance=13, native_cases_with_cutoff_ties=3,
                native_tie_limitation="Exact neighbor searches can select different individual cells at an active "
                "distance tie and change imputed expression. For the 500-cell release example, the largest "
                "observed difference was 0.0184 under default settings. Reusing the original graph "
                "reproduced those expression values exactly.",
                study_summary="P062 reported MAGIC 3.0.0 imputation for violin plots. On two public wild-type "
                "hippocampal libraries, all 139,302 selected expression values across 23,217 nuclei matched "
                "direct Python. The native comparison on 1,024 balanced nuclei matched to a maximum absolute "
                "difference of 4.22 × 10⁻⁹ across 6,144 values. Both violin exports matched their grouping "
                "and numerical summaries. The authors’ historical plotting matrix and settings were unavailable.")
