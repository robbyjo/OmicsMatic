"""Verify the measured scientific commit before crediting NS-Forest in the paper catalog."""
from hashlib import sha256
import json
import re
import subprocess
from pathlib import Path

from dragen_catalog import raw_git
from paper_role_publication import require

ROOT=Path(__file__).resolve().parents[2]
DOC="docs/literature/ns-forest/"
SCRIPTS="tools/literature/ns-forest/"
RESOURCES="src/main/resources/org/jlinalg/nsforest/"


def verify_evidence(commit):
    require(re.fullmatch(r"[0-9a-f]{40}",commit or "") is not None,"Supply the full scientific commit")
    paths=subprocess.check_output(["git","ls-tree","-r","--name-only",commit,"--",DOC,SCRIPTS,RESOURCES,
        "src/main/java/org/jlinalg/cli","src/test/java/org/jlinalg/cli"],cwd=ROOT,text=True,encoding="utf8").splitlines()
    paths=[p for p in paths if (p.startswith((DOC,SCRIPTS,RESOURCES)) or p.rsplit("/",1)[-1].startswith("NSForest")
           or p.endswith("/JLinAlgCli.java")) and p.rsplit("/",1)[-1] not in {"check_catalog.cjs","CATALOG-SCOPE.json","REGISTRY.json"}
           and "CLEANUP" not in p]
    hashes={p:sha256(raw_git(commit,p)).hexdigest() for p in paths}
    def read(name):
        return json.loads(raw_git(commit,DOC+name+".json"))

    article=read("ARTICLE-SOURCE")
    require(article["reported_version"]=="2.0" and article["reported_nuclei_per_sample"]==4865 and
            article["preprocessing_comment_nuclei_per_sample"]==4671 and not article["final_invocation_present"]
            and len(article["identical_function_bodies"])==5 and article["study_function_defaults"]["n_trees"]==30000,
            "P096 source version, sampling or marker selection differs")
    package=read("PACKAGED-VALIDATION")
    jar=package["jar_sha256"]
    require(package["status"]=="PASS" and set(package["help"])=={"original","select","score","study"}
            and package["known_panels"]==package["selected_panels"]==2
            and all(t["tests"] and not any(t[k] for k in ("failures","errors","skipped")) for t in package["tests"].values())
            and package["expected_exits"]=={"unknown_operation":2,"missing_expression":3,"missing_gene_in_present_expression":2},
            "Packaged CLI checks differ")
    require(all(hashes["src/main/resources/"+p]==h for p,h in package["packaged_resources"].items())
            and hashes[RESOURCES+"Script_15.py"]==article["script_sha256"]["Script_15.py"]
            and hashes[RESOURCES+"nsforest_upstream.py"]==article["upstream_module_sha256"],
            "Packaged original source or attribution changed")
    panels=read("PANEL-VALIDATION")
    require(panels["status"]=="PASS" and panels["jar_sha256"]==jar and
            panels["script_15_sha256"]==hashes[RESOURCES+"Script_15.py"] and
            panels["evaluator_sha256"]==hashes[SCRIPTS+"compare_published_panels.py"],"Study panel evaluation source differs")
    cases=panels["cases"]
    for age,n,k in (("pediatric",74,202),("adult",75,196)):
        item=cases[age]
        require((item["scored_panels"],item["marker_pairs"],item["cells"],item["clusters_in_matrix"])==(n,k,28026,75)
                and item["native_source_mismatches"]==0 and item["all_source_native_equal"]
                and item["genuine_source_subsets_evaluated"]>=n and 0<=item["equal_published_fbeta_within_1e_12"]<=n,
                "Native versus original full-panel cohort comparison differs")

    panel_archive=read("PANEL-ARCHIVE")
    require(panel_archive["full_member_readback"] and panel_archive["threshold_rows"]==398
            and all(panel_archive["members_sha256"][age+"-published-panel-comparison.tsv"]==p["comparison_sha256"]
                    for age,p in cases.items()),"Private panel comparison archive differs")
    expression=read("STUDY-EXPRESSION")
    refs=read("STUDY-REFERENCES")
    workbook=read("STUDY-VALIDATION")
    require(expression["status"]==refs["status"]==workbook["status"]=="PASS" and
            expression["original_nuclei"]==144438 and expression["original_donors"]==12
            and expression["source_donor_minimum"]==4671 and expression["missing_published_genes"]==0
            and expression["published_count_cells_compared"]==expression["exact_count_agreement"]==150
            and not expression["original_historical_barcodes_available"],"Incorrect original expression cohort")
    require(expression["panels_tsv_sha256"]==panels["panels_sha256"] and all(
            expression["cohorts"][age]["rna_features"]==32037
            and expression["cohorts"][age]["published_gene_expression_sha256"]==case["source_expression_sha256"]
            and expression["cohorts"][age]["label_table_sha256"]==case["source_cell_labels_sha256"]
            for age,case in cases.items()),"Panel reanalysis is not linked to the verified cohorts")
    require(len(refs["references"])==5 and all(x["full_byte_readback"] and x["generation"] for x in refs["references"])
            and expression["object_sha256"] in {x["sha256"] for x in refs["references"]}
            and workbook["jar_sha256"]==jar and workbook["source_counts_and_flags_agree"]
            and workbook["shared_gene_symbols"]==76 and workbook["shared_subtype_gene_pairs"]==68
            and workbook["expanded_list_rows"]==3229 and workbook["published_count_rows"]==75
            and workbook["cohorts"]=={
                "pediatric":{"data7_nuclei":28026,"reported_subtype_panels":74,"minimal_marker_pairs":202,"distinct_genes":157},
                "adult":{"data7_nuclei":28026,"reported_subtype_panels":75,"minimal_marker_pairs":196,"distinct_genes":153}}
            and workbook["all_common_outputs_identical_across_runs"]
            and workbook["verifier_sha256"]==hashes[SCRIPTS+"verify_p096_study.py"],
            "Workbench, supplement or original input verification differs")
    check_discovery(read,hashes,jar)
    n=cases["pediatric"]["equal_published_fbeta_within_1e_12"]
    m=cases["adult"]["equal_published_fbeta_within_1e_12"]
    detail=("The upstream adapter fits the original NS-Forest models. Java selects markers from ranked features, "
            "scores supplied panels, and reads the published age-specific marker workbooks. Across both reconstructed "
            "cohorts, every published panel produced the same confusion counts and F-beta in Java and Script 15.")
    summary=(f"The temporal cortex analysis reconstructed 28,026 nuclei per age group. Java and the original decision-tree "
             f"procedure agreed on all 149 published panels. F-beta matched the workbook within 1e−12 for {n} of "
             f"74 pediatric panels and {m} of 75 adult panels. The all-gene 24-tree fit recovered both published markers for one pediatric astrocyte subtype. Other discovery runs are documented with their "
             "input cohorts, target clusters and tree counts.")
    return dict(scientific_commit=commit,jar_sha256=jar,article=article,files_sha256=hashes,qualified_scope=detail,summary=summary,
                native_commands=["nsforest select","nsforest score","nsforest study"],upstream_commands=["nsforest original"],
                full_study_workflows_reproduced=False)


def check_discovery(read, hashes, jar):
    native=read("NATIVE-VALIDATION")
    require(native["status"]=="PASS" and native["jar_sha256"]==jar,"Native original comparison used another JAR")
    full=native["whole_pediatric_target"]
    require((full["trees"],full["forest_features"],full["nuclear_expression_observations"],full["background_clusters"])
            ==(24,32037,28026,75) and full["markers"]==["ADGRV1","SLC1A3"] and full["confusion_counts"]=={
                "true_positives":2033,"false_positives":315,"false_negatives":429,"true_negatives":25249},
            "Full-cohort marker selection differs")
    for name,clusters,stumps,combinations in (("pbmc-64",10,60,630),("cortex-1000",3,17,157),
                                              ("cortex-30000",1,6,63),("cortex-full-24",1,6,63)):
        case=native["cases"][name]
        require(case["jar_sha256"]==jar and case["ordered_marker_lists_matched"]==clusters
                and case["fitted_stumps"]["rows"]==stumps and case["fitted_stumps"]["maximum_absolute_errors"]["threshold"]==0
                and case["enumerated_conjunctions"]["rows"]==combinations and
                set(case["enumerated_conjunctions"]["exact_count_fields"])=={"TN","FP","FN","TP"}
                and max(case["enumerated_conjunctions"]["maximum_absolute_errors"].values())<1e-12,
                "Original marker selection, stump thresholds or confusion counts differ for "+name)
    check_original(read,hashes,jar)


def check_original(read, hashes, jar):
    source=read("UPSTREAM-VALIDATION")
    require(source["status"]=="PASS" and source["package_jar_sha256"]==jar and
            source["source_release"]["upstream_distribution_version"]=="3.9.2.3" and
            all(hashes[SCRIPTS+n]==h for n,h in source["verification_scripts_sha256"].items())
            and all(hashes[RESOURCES+n]==h for n,h in source["source_release"]["bundled_resources_sha256"].items())
            and hashes[DOC+"UPSTREAM-ENVIRONMENT.lock"]==source["linux_env"]["explicit_lock_sha256"],
            "Original runtime, executable or validation sources differ")
    for name,trees,targets in (("upstream",1000,3),("study",30000,1)):
        c=source["comparison"][name]
        require(c["source_trees"]==trees and c["completed_target_count"]==targets
                and len(c["output_comparisons"])==3 and all(x["separate_direct_run_byte_equal"]
                    for x in c["output_comparisons"].values())
                and c["candidate_exchange"]["expression_mismatches"]==0,
                "Genuine direct and packaged model comparison differs")
    c=source["comparison"]["full-pediatric"]
    outcome=read("STUDY-VALIDATION")["unrestricted_pediatric_24_tree_comparison"]
    require(c["source_trees"]==24 and c["candidate_exchange"]["expression_values_compared"]==420390
            and c["candidate_exchange"]["expression_mismatches"]==0
            and c["output_comparisons"]["NSForest_markers.csv"]["sha256"]==outcome["source_sha256"]
            and outcome["original_selected_genes"]==outcome["published_genes"]==["ADGRV1","SLC1A3"]
            and abs(outcome["original_fbeta"][0]-outcome["published_fbeta"][0])<1e-12
            and outcome["other_published_subtypes_not_queried"]==73, "All-gene marker discovery differs")
    controls=source["source_status_controls"]
    require(controls["all-skipped"]["status"]=="completed-no-result" and controls["some-skipped"]["status"]=="completed-with-skips"
            and {k:v["exit"] for k,v in controls.items()}=={"some-skipped":0,"all-skipped":0,"missing-h5ad":3,
                "missing-target-file":3,"missing-executable":3,"missing-dependencies":3,
                "invalid-label":2,"invalid-parameters":2,"occupied-output":2}, "Original status behavior differs")
    require(source["retained_study_archive"]["complete_readback"] and read("NATIVE-STUDY-ARCHIVE")["all_members_read_back"]
            and read("STUDY-ARCHIVE")["verified_regular_members"]==7,"Missing verified scientific results")
