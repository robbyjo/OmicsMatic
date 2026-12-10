"""Verify the P046 scDist qualification using immutable Git objects."""
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/scdist/"
TOOLS = "tools/literature/scdist/"
UPSTREAM = "a198d22a2121474f5b0ebe53f2bd3c7d56fabb84"
AUTHORS = "353b9a93ec420b20c7cf2e2f3949e36759a3af04"
CODE = "9abe5bc4b9dab77eb3b61d4c57f395141eed4cb5"
JAR = "fb50bb6a1292da563a5cd7bd86433d8a8110702b47fff2b99dc8816ca27e0251"
ARMS = ("sh4", "sh7")
CLASSES = {"AC", "IPC-Glia", "IPC-eN", "IPC-iN", "OPC", "RG", "eN", "iN"}
PUB_SHA = "62920ea48214d61c5a4ab3b5da898b14bda2f69b2b68c71507f259cc15f89def"
MEX_SHA = "eb9e9ca760269983522477b4bfc3607f3b92322b2e3e2227449564d7cce3d590"
COMMANDS = {"fit-original", "compare-original", "summarize-pcs", "dist-genes"}


def require(ok, item):
    if not ok:
        raise ValueError("Incomplete scDist evidence: " + item)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def valid_sha(value):
    return isinstance(value, str) and re.fullmatch("[0-9a-f]{64}", value) is not None


def within(value, lo, hi):
    return isinstance(value, (int, float)) and math.isfinite(value) and lo <= value <= hi


def git(*args, **kwargs):
    return subprocess.check_output(["git", *args], cwd=ROOT, **kwargs)


def blobs(pin, paths):
    require(isinstance(pin, str) and re.fullmatch("[0-9a-f]{40}", pin) and
            git("cat-file", "-t", pin).strip() == b"commit", "immutable Git commit")
    paths = sorted(set(paths))
    refs = "".join(pin + ":" + path + "\n" for path in paths)
    raw = git("cat-file", "--batch", input=refs.encode())
    pos = 0
    contents, ids = {}, {}
    for path in paths:
        end = raw.index(b"\n", pos)
        header = raw[pos:end].decode().split()
        require(len(header) == 3 and header[1] == "blob", path)
        length = int(header[2])
        contents[path] = raw[end + 1:end + 1 + length]
        ids[path] = header[0]
        pos = end + length + 2
        require(raw[pos - 1:pos] == b"\n" and len(contents[path]) == length, path)
    require(pos == len(raw), "complete Git evidence stream")
    return contents, ids


def check_build(pin, report):
    require((report["status"], report["source_commit"], report["jar_sha256"], report["jar_bytes"]) ==
            ("PASS", CODE, JAR, 255889982), "tested distribution")
    subprocess.run(["git", "merge-base", "--is-ancestor", CODE, pin], cwd=ROOT, check=True)
    tests = {"org.jlinalg.cli.ScDist" + name + "Test": count
             for name, count in (("NativeCli", 4), ("GenesCli", 2), ("Original", 4))}
    require(report["test_groups"] == tests and report["total_tests"] == 10 and
            report["unknown_operation_exit"] == 2, "focused tests and diagnostic")
    helps = {("--help",), ("scdist", "--help")} | {("scdist", name, "--help") for name in COMMANDS}
    require(set(map(tuple, report["help_commands"])) == helps, "four public commands")
    sources = report["source_blob_sha256"]
    for name in ["ScDistCli", "ScDistOriginal", "ScDistGenesCli", "ScDistNativeCli", "ScDistNativeModel", "JLinAlgCli"]:
        require("src/main/java/org/jlinalg/cli/" + name + ".java" in sources and
                "org/jlinalg/cli/" + name + ".class" in report["packaged_class_sha256"], name)
    require({"src/main/resources/org/jlinalg/cli/scdist/" + name for name in ("original.R", "compare-original.R")}
            <= sources.keys() and all(valid_sha(v) for v in report["packaged_class_sha256"].values()),
            "packaged R workers and Java classes")
    compiled, _ = blobs(CODE, sources)
    scientific, _ = blobs(pin, sources)
    require(compiled == scientific and all(sha(compiled[path]) == digest for path, digest in sources.items()),
            "build and scientific commit source bytes")


def check_references(d):
    rel = d["ORIGINAL-REFERENCES"]
    require(rel["status"] == "PASS" and rel["release"] == "1.1.5" and rel["commit"] == UPSTREAM and
            len(rel["dependencies"]) == 56 and all(valid_sha(x["sha256"]) and x["bytes"] > 0 for x in rel["dependencies"]),
            "release and dependency restoration")
    public = d["STUDY-REFERENCES"]
    require(public["status"] == "PASS" and public["journal"]["workbook_sha256"] == PUB_SHA and
            public["processed_assets"]["LHX2.mex.tar.gz"]["sha256"] == MEX_SHA, "study sources")
    expected = {
        "1796932672571612": (4847160, "ceeabd863b1f5f3546ffb5d3e43322a2e9faf01090a70fa847544c06177923c8"),
        "1796932673910970": (75725465, "f8a89bd089f993433e61334a2e383eb3b5e09de17d73b467b9e0207e40fe7fc9"),
        "1796932729136292": (492342315, MEX_SHA),
        "1796932751819730": (6271, "5288794a54b9a3a036bee7fb1fb01bb1b079b57fe5b24df8d3f521cf62091a54"),
    }
    observed = {}
    for record in [*rel["objects"], *public["pinned"]]:
        generation = str(record["generation"])
        require(record["uri"] + "#" + generation in record["restore"] and
                record.get("full_readback", record.get("complete_generation_readback")) is True, "full generation " + generation)
        observed[generation] = (record["bytes"], record["sha256"])
    require(observed == expected, "four archived objects")
    pdf = d["STUDY-FIGURE-REFERENCE"]
    require(pdf["status"] == "PASS" and pdf["full_generation_readback"] and
            (str(pdf["generation"]), pdf["bytes"], pdf["sha256"]) == ("1796933530347242", 24356458,
            "82ff7df9c9e33b35ba3b067802fa7c64ff53483d20bdd1290bde57b78f11bdc7") and
            pdf["sha256"] == d["STUDY-FIGURE"]["pdf_sha256"] and pdf["uri"]+"#"+str(pdf["generation"]) in pdf["restore"],
            "publisher PDF generation and measured figure")


def check_native(n):
    require((n["status"], n["source_commit"], n["jar_sha256"]) == ("PASS", UPSTREAM, JAR) and
            n["versions"][1:] == ["1.1.5", "2.2.63", "5.4.0"] and n["seed_repeat_identical"],
            "installed R namespace and repeatable native seed")
    require(n["monte_carlo"] == {"native_posterior": 10000, "native_null": 100000,
                                "independent_posterior": 100000, "independent_null": 400000}, "Monte Carlo samples")
    require(n["gene_rows"] == 277 and within(n["max_abs_gene_difference"], 0, 1e-10), "signed gene projections")
    require({k: (v["cells"], v["pcs"]) for k, v in n["cases"].items()} ==
            {"PBMC": (80, 6), "mixed": (160, 6), "null": (80, 5)}, "measured, mixed-model, and near-null PC controls")
    for name, case in n["cases"].items():
        require(case["passed"] and case["truncate_verified"] and case["prior_components"] >= 1 and
                within(case["max_abs_prior_weight_difference"], 0, 1e-7) and
                within(case["max_abs_prior_endpoint_difference"], 0, 1e-10), name + " fitted prior")
        exact = case["deterministic_differences"]
        require(exact.keys() == {"D.hat", "D.se", "W", "W.max"} and all(within(v, 0, 1e-8) for v in exact.values()),
                name + " deterministic summaries")
        for label, target in (("D.post.med", .5), ("D.post.lb", .025), ("D.post.ub", .975)):
            q = case["posterior"][label]
            left, right = q["reference_cdf_left"], q["reference_cdf_right"]
            error = max(0., left - target, target - right)
            require(0 <= left <= right <= 1 and q["target"] == target and q["cdf_error"] == error and error < .02,
                    name + " posterior " + label)
        for label in ("p.sum", "p.max"):
            q = case["null_test"][label]
            p = q["large_reference"]
            tol = 6 * math.sqrt(p*(1-p)*(1/100000+1/400000)) + 2/100001
            require(q["passed"] and within(p, 0, 1) and abs(p-q["native"]) <= tol and
                    math.isclose(q["monte_carlo_tolerance"], tol), name + " " + label)
    expected = {"pbmc-default": (230, 10), "pbmc-caption-three": (230, 6), "ties": (8, 4),
                "overlap": (8, 8), "short": (3, 3), "zero": (8, 2), "recycled": (8, 6)}
    ranks = n["dist_genes"]
    require({k: (c["genes"], c["visible_labels"]) for k, c in ranks.items()} == expected and
            all(c["passed"] and c["colors_and_ranks_equal"] and c["reference_annotations_equal"] for c in ranks.values()),
            "signed ranking, labels, ties, small assays and endpoint annotations")


def check_original(d, payload):
    orig = d["ORIGINAL-QUALIFICATION"]
    require((orig["status"], orig["source_release"], orig["source_commit"], orig["jar_sha256"]) ==
            ("PASS", "1.1.5", UPSTREAM, JAR) and
            orig["reference_script_sha256"] == sha(payload[TOOLS+"runtime_reference.R"]), "authentic fitting runtime")
    require(orig["cases"].keys() == {"fixed", "mixed", "weighted", "multi", "continuous", "dense", "sparse"},
            "upstream fixed/mixed/control estimates")
    for name, c in orig["cases"].items():
        require((c["fitted_clusters"], c["below_minimum_clusters"], c["pc_rows"], c["gene_rows"], c["loading_rows"]) ==
                (2, 1, 8, 128, 512) and c["fit_rds_compared"] and valid_sha(c["rows_sha256"]) and
                within(c["max_absolute_difference"], 0, 1e-8) and c["mixed"] == (name in {"mixed", "weighted"}) and
                c["weights"] == (name == "weighted"), name)
    errors = {"unmatched-cells": 2, "unnamed-rds": 2, "nonmatrix-rds": 2, "unknown-reference": 2,
              "missing-library": 3, "missing-interpreter": 3}
    require({k:v["exit_code"] for k,v in orig["boundaries"].items()} == errors and
            all(v["action_confirmed"] and v["fit_withheld"] for v in orig["boundaries"].values()), "original diagnostics")
    comp = d["COMPARISON-QUALIFICATION"]
    require(comp["status"] == "PASS" and comp["upstream"] == "scDist 1.1.5" and comp["jar_sha256"] == JAR and
            comp["source_commit"] == UPSTREAM and comp["control_script_sha256"] == sha(payload[TOOLS+"qualify_compare.R"]),
            "upstream between-cell-type operation")
    require(comp["cases"].keys() == {"pbmc", "weighted", "rank-limit", "one-type"}, "all comparison behaviors")
    for name, c in comp["cases"].items():
        n = 1 if name == "one-type" else 3
        require(c["direct_exit"] == c["packaged_exit"] == 0 and
                c["original_matrix_identical"] == c["original_plot_data_identical"] == "TRUE" and
                int(c["cells"]) == 80 and int(c["genes"]) == (12 if name == "rank-limit" else 230) and
                int(c["types"]) == int(c["condition_distances"]) == n and int(c["matrix_values"]) == n*n and
                int(c["distinct_pairs"]) == n*(n-1)//2, name + " complete matrices")
        zeros = int(c["source_zero_pairs"])
        require(zeros == 3 if name == "rank-limit" else zeros == 0, name + " zero and failed pair distinction")


def check_publication(d):
    role = d["STUDY-SOURCE-ROLES"]
    study = role["papers"]["P046"]
    require(role["status"] == "PASS" and role["frozen_papers"] == 250 and role["direct_uses"] == 1 and
            role["full_xml_hits"] == ["P046"] and role["package_version"] == "1.1.5" and
            role["normalization_version"] == "0.4.3" and study["doi"] == "10.1038/s41586-026-10987-6" and
            study["primary"]["paragraph"] == 48 and study["primary"]["sha256"] ==
            "00f756f3938c6e375d58bf4d3b45de3442e1cbe876f51f93af14040144ce8bb6", "frozen study attribution")
    code = d["STUDY-CODE"]
    require(code["status"] == "PASS" and code["commit"] == AUTHORS and code["archive_sha256"] ==
            "4a8b0300c712e75f390c6729b45f62784b004c2be22756a4c2c60297d4001de3" and
            (code["all_files"], code["code_files"]) == (259, 185) and not code["original_named_artifacts_present"],
            "author archive and availability of historical normalized objects")
    expected = {"sh4": ("e1b787f9d033cfbb67e188b974bb7091acdf437825191bb104bca3337f7b20a2", [31], [38, 41]),
                "sh7": ("6ed873cf109ed7c4d010638476a691b644a8bb5fdcf85b71d57f1559833b317c", [38], [48, 51, 54, 57])}
    require(len(code["matches"]) == len(expected), "two deposited analysis scripts")
    for arm, (digest, fits, plots) in expected.items():
        c = code["matches"]["Fig3/scRNA-seq/scDist_"+arm+".R"]
        require((c["sha256"], c["fitted_scDist"], c["distGenes_calls"]) == (digest, fits, plots) and
                all(c[k] for k in ("extracted_sct_data_layer", "condition_and_batch", "random_orig_ident", "cluster_class"))
                and not c["explicit_seed"] and not c["featureImportance_calls"], arm+" published model and signed labels")
    inp, qc = d["STUDY-INPUTS"], d["STUDY-MATRIX-CHECK"]
    require(inp["status"] == "PASS" and inp["workbook_sha256"] == PUB_SHA and
            (inp["cells"], inp["features"], inp["nonzero"]) == (29379, 36602, 159158885) and
            inp["identical_workbook_and_matrix_order"] and inp["matched_unique_barcodes"] == inp["cells"] and
            (inp["replicate_levels"], inp["batch_levels"]) == (12, 4), "measured P046 RNA input and metadata")
    require(qc["status"] == "MEASURED" and qc["barcodes"] == qc["total_count_exact"] == qc["detected_feature_exact"] ==
            qc["reported_mt_percent_agrees_at_1e_6"] == inp["cells"] and qc["features"] == inp["features"] and
            qc["nonzero"] == inp["nonzero"], "three independent per-cell QC comparisons")
    fig = d["STUDY-FIGURE"]
    require(fig["status"] == "PASS" and fig["workbook_sha256"] == PUB_SHA and
            (fig["point_estimates"], fig["interval_endpoints"], fig["verified_caps"]) == (16, 32, 32) and
            fig["max_absolute_error_points"] < fig["tolerance_points"] == .05 and
            fig["matched_marker_assignment"] == {"circle": "sh4", "triangle": "sh7"} and
            fig["alternative_assignment_max_absolute_error_distance"] > 6 and
            "Twelve" in fig["extended_data_5c"]["visible_panel"] and "three" in fig["extended_data_5c"]["caption"],
            "publisher distance panel and ED5c visual/caption discrepancy")
    reports = {(v["Knock_Down"], v["Cell_Type"]): v for v in inp["public_class_results"]}
    require(reports.keys() == {(a, c) for a in ARMS for c in CLASSES} and len(fig["rows"]) == 16, "16 published intervals")
    require({(r["table_contrast"], r["cell_type"]) for r in fig["rows"]} == reports.keys(), "figure class assignments")
    for r in fig["rows"]:
        studyrow = reports[r["table_contrast"], r["cell_type"]]
        values = [float(studyrow[k]) for k in ("Distance", "Low", "High")]
        require(all(math.isclose(x, y, abs_tol=1e-12, rel_tol=0) for x,y in zip(values, r["table"], strict=True))
                and all(abs(x-y) < .001 for x,y in zip(values, r["figure"], strict=True)), "figure markers and interval ends")
    return reports


def check_install(installer, study, payload):
    versions = installer["runtime_versions"]
    require(installer["status"] == "PASS" and installer["release"] == versions["scDist"] == "1.1.5" and
            versions["sctransform"] == "0.4.3" and versions["ashr"] == "2.2.63" and
            installer["source_sha256"] == "ceeabd863b1f5f3546ffb5d3e43322a2e9faf01090a70fa847544c06177923c8" and
            installer["support_archives"] == 56 and installer["support_bundle_sha256"] ==
            "f8a89bd089f993433e61334a2e383eb3b5e09de17d73b467b9e0207e40fe7fc9", "qualified private installation")
    path = TOOLS + "runtime_install.py"
    source = installer["installer_commit"]
    require(source == "136ed4653b67f8fb5e7794282385326c65997088", "qualified installer source")
    subprocess.run(["git", "merge-base", "--is-ancestor", source, study], cwd=ROOT, check=True)
    require(blobs(source, [path])[0][path] == payload[path] and sha(payload[path]) == installer["installer_sha256"],
            "independently tested installer content")
    for key in ("fresh_namespace_path_checked", "local_source_with_visible_dependencies",
                "verified_supplement_with_shared_precise_versions", "wrong_source_rejected",
                "wrong_supplement_rejected", "output_absent_on_digest_failure"):
        require(installer["setup"][key] is True, "installer control " + key)


def check_arm(arm, case, reports, inputs):
    from statistics import median
    norm = case["normalization"]
    require(case["status"] == "MEASURED" and case["condition"] == arm and
            case["direct_reference"] == "scDist 1.1.5" and
            norm["contrast"] == arm and norm["sctransform"] == "0.4.3" and
            norm["cells"] == inputs["condition_counts"][arm] + inputs["condition_counts"]["Ctrl"] and
            0 < norm["retained_features"] <= inputs["features"] and norm["nonzero_values"] > 0,
            arm + " normalized RNA and full case-control population")
    require((case["classes"], case["pcs"], case["signed_gene_rows"]) == (8, 160, 8*norm["retained_features"]) and
            case["posterior_oracle_draws"] == 200000 and case["posterior_oracle_seed"] == 2641 and
            case["native_null_tests_within_6_MC_SE"] and within(case["max_native_CDF_error"], 0, .02),
            arm + " native posterior calibration")
    for field in ("direct_adapter_summary_relative_error", "direct_adapter_PC_relative_error",
                  "direct_adapter_gene_relative_error", "native_deterministic_summary_relative_error",
                  "native_gene_relative_error"):
        require(within(case[field], 0, 1e-10 if field.startswith("native") else 1e-8), arm + " " + field)
    plot_clusters = ("RG", "AC") if arm == "sh4" else ("RG", "AC", "IPC-eN", "eN")
    plots = case["signed_plot_data"]
    require(plots.keys() == {"plot-" + cl + "-" + str(n) for cl in plot_clusters for n in (3, 5)} and
            all(r["rows"] == norm["retained_features"] and r["labels_mismatching"] == r["colors_mismatching"] == 0
                and within(r["value_error"], 0, 1e-8) for r in plots.values()), arm + " signed ranks and labels")
    entries = case["published_comparisons"]
    require(len(entries) == 8 and {r["class"] for r in entries} == CLASSES, arm + " eight class comparisons")
    inside, differences = 0, []
    for entry in entries:
        cl = entry["class"]
        pub, replay = entry["published"], entry["replay"]
        source = reports[arm, cl]
        require(all(math.isclose(pub[key], float(source[col]), rel_tol=1e-12, abs_tol=1e-15) for key,col in
                    (("median","Distance"),("low","Low"),("high","High"),("p","P-Val"))), arm+" source worksheet "+cl)
        require(all(within(x["median"], x["low"], x["high"]) and within(x["p"], 0, 1) for x in
                    (pub, replay, entry["native"])) and entry["independent_p_mc_pass"] and
                within(entry["cdf_max_error"], 0, .02), arm+" distance uncertainty "+cl)
        in_interval = pub["low"] <= replay["median"] <= pub["high"]
        require(in_interval == entry["manuscript_interval_contains_replay_median"], arm+" interval overlap "+cl)
        inside += in_interval
        differences.append(abs(replay["median"] - pub["median"]))
    require(inside == case["classes_with_replay_median_inside_published_interval"] and
            math.isclose(max(differences), case["maximum_absolute_published_difference"], abs_tol=1e-10) and
            math.isclose(median(differences), case["median_absolute_published_difference"], abs_tol=1e-10) and
            within(case["published_median_rank_spearman"], -1, 1), arm + " empirical historical differences")
    return dict(classes=8, pcs=160, signed_gene_rows=case["signed_gene_rows"], interval_overlap=inside,
                median_absolute_distance_difference=median(differences), max_absolute_distance_difference=max(differences),
                published_rank_correlation=case["published_median_rank_spearman"])


REPORTS = ("BUILD-QUALIFICATION", "NATIVE-QUALIFICATION", "ORIGINAL-QUALIFICATION", "ORIGINAL-INSTALLER",
           "ORIGINAL-REFERENCES", "COMPARISON-QUALIFICATION", "STUDY-CODE", "STUDY-SOURCE-ROLES", "STUDY-INPUTS",
           "STUDY-MATRIX-CHECK", "STUDY-REFERENCES", "STUDY-FIGURE", "STUDY-FIGURE-REFERENCE", "STUDY-SH4-COMPARISON",
           "STUDY-SH7-COMPARISON", "STUDY-QUALIFICATION")
DRIVERS = ("native_reference.R", "native_qualify.py", "qualify_compare.R", "qualify_comparison.py", "check_build.py",
           "check_figure.py", "runtime_install.py", "runtime_reference.R", "runtime_qualify.py", "study_inputs.py",
           "study_direct.R", "study_counts.R", "study_compare.R", "study_roles.py", "study_code.py", "study_packaged.py",
           "study_normalize.R", "study_references.py", "study_qualify.py")


def verify_evidence(study):
    require(isinstance(study, str) and re.fullmatch("[0-9a-f]{40}", study) and
            git("cat-file", "-t", study).strip() == b"commit", "immutable science commit")
    optional = {"STUDY-SH4-COMPARISON", "STUDY-SH7-COMPARISON", "STUDY-QUALIFICATION"}
    names = set(git("ls-tree", "-r", "--name-only", study, "--", DOC).decode().splitlines())
    present = {name for name in optional if DOC+name+".json" in names}
    require(not present or present == optional, "all three final study reports together")
    reports_to_read = [name for name in REPORTS if name not in optional or name in present]
    paths = ([DOC + name + ".json" for name in reports_to_read] + [TOOLS + path for path in DRIVERS] +
             [DOC + path for path in ("PAPERS.md", "NATIVE.md", "ORIGINAL.md", "COMPARISON.md")])
    payload, object_ids = blobs(study, paths)
    d = {name:json.loads(payload[DOC+name+".json"]) for name in reports_to_read}
    expected_bytes = {
        TOOLS+"native_reference.R": "3948bc96d7acfa00862d2d2a661b1c9485d2a0afdab581ae4ad7659a47ba62a9",
        TOOLS+"native_qualify.py": "6e712f3e7cd517e99ca19b3d77cee938619148e07de8db9ef601dd50d62e37df",
        DOC+"NATIVE-QUALIFICATION.json": "06a0ca46d26c7cf0853f5f5a81f793696e7dcc795751e67d68ee015223c6cee6",
        DOC+"COMPARISON-QUALIFICATION.json": "4f69291dfaf3c80be7ff34d3166ea288889002352856505687799567b1abb262",
        DOC+"ORIGINAL-QUALIFICATION.json": "846c6e1a0fd68b99ef29078bf7834a9c656c6b1160f31451b850dd5bd140172c",
    }
    require(all(sha(payload[path]) == expected for path,expected in expected_bytes.items()),
            "exact comparison reports and native oracle source")
    check_build(study, d["BUILD-QUALIFICATION"])
    check_references(d)
    check_install(d["ORIGINAL-INSTALLER"], study, payload)
    check_original(d, payload)
    check_native(d["NATIVE-QUALIFICATION"])
    reports = check_publication(d)
    role = ("P046 used scDist 1.1.5 on SCTransform-normalized single-cell expression to estimate condition "
            "distances by cell class. The two deposited scripts fit condition and batch as fixed effects and "
            "replicate (orig.ident) as a random intercept. Six distGenes calls rank signed gene effects.")
    base = dict(status="PASS", study=study, jar_sha256=JAR, evidence_sha256={p:sha(v) for p,v in payload.items()},
                evidence_git_blobs=object_ids, paper_reported_version="1.1.5", validated_runtime_versions=["1.1.5"],
                reviewed_study_role=role, cells=29379, features=36602, confirmed_published_medians=16,
                confirmed_published_interval_endpoints=32, native_control_gene_projections=277,
                native_control_signed_plot_rows=495, historical_normalized_object_available=False,
                historical_exact_gene_label_selection_verified=False)
    if not present:
        return dict(base, study_replay_status="pending", class_contrasts=0, pcs=0,
                    study_summary=("Three native PC controls, seven signed gene-ranking comparisons, seven original "
                    "fits and four between-cell-type controls passed. All 29,379 published barcodes and three cell QC "
                    "measures matched. An independent Figure 3d readback confirmed 16 published medians and 32 interval "
                    "endpoints. Full-matrix comparisons with the published estimates remain pending at this snapshot. "
                    "The original normalized object and analysis seed were unavailable. Extended Data Fig. 5c displays "
                    "twelve expression UMAPs, although its caption describes three highlighted genes."))
    arms = {arm:check_arm(arm, d["STUDY-"+arm.upper()+"-COMPARISON"], reports, d["STUDY-INPUTS"]) for arm in ARMS}
    final = d["STUDY-QUALIFICATION"]
    require(final["jar_sha256"] == JAR and final["status"] == "PASS", "full packaged P046 assessment")
    require((final["public_study_cells"], final["published_class_comparisons"], final["principal_component_rows"]) ==
            (29379, 16, 320) and (final["scDist"], final["sctransform"], final["seed_original"], final["seed_native"]) ==
            ("1.1.5", "0.4.3", 1, 2026) and final["posterior_reference_draws"] == 200000 and
            final["posterior_cdf_tolerance"] == .02 and final["p_value_MC_SE_multiplier"] == 6 and
            final["source_adapter_relative_tolerance"] == 1e-8 and final["native_deterministic_relative_tolerance"] == 1e-10
            and set(final["cases"]) == set(ARMS), "complete study design and comparison tolerances")
    limits = " ".join(final["historical_limits"])
    require(all(term in limits for term in ("starting Seurat object", "original model fits", "RNG state", "UMAPs")),
            "historical normalization, stochastic fit, and figure limitations")
    for arm, actual in arms.items():
        rec = final["cases"][arm]
        path = DOC+"STUDY-"+arm.upper()+"-COMPARISON.json"
        require(rec["file"] == Path(path).name and rec["sha256"] == sha(payload[path]) and
                (rec["classes"],rec["pc_rows"],rec["signed_gene_rows"]) ==
                (actual["classes"],actual["pcs"],actual["signed_gene_rows"]) and
                rec["classes_with_replay_median_inside_published_interval"] == actual["interval_overlap"] and
                rec["source_and_adapter_meet_tolerance"] and rec["native_summaries_meet_tolerance"] and
                rec["six_source_calls_and_untuned_three_label_sensitivity_within_tolerance"], arm+" numerical receipt binding")
    overlap = sum(c["interval_overlap"] for c in arms.values())
    maximum = max(c["max_absolute_distance_difference"] for c in arms.values())
    summary = (f"The released count matrix matched metadata and three QC measures for all 29,379 cells. "
               f"Reconstructed fits covered eight classes in two contrasts (320 PC effects). "
               f"{overlap} of 16 new posterior medians fell within the published intervals. The largest absolute "
               f"distance difference was {maximum:.3g}. The normalized Seurat object and historical seed were unavailable. "
               "Independent figure readback matched 16 published medians and 32 interval endpoints. The scripts "
               "select five genes per signed tail by default. Extended Data Fig. 5c shows twelve expression UMAPs, "
               "and its caption mentions three highlighted genes. The exact historical label selection is unresolved.")
    return dict(base, study_replay_status="complete", study_summary=summary, class_contrasts=16, pcs=320,
                classes_inside_published_intervals=overlap, class_comparisons=arms)
