"""Require measured P008 evidence from an immutable scientific commit before granting one family credit."""
import hashlib
import json
from pathlib import Path
import re
import subprocess

from dragen_catalog import raw_git
from paper_role_publication import require

ROOT = Path(__file__).resolve().parents[2]
DOC = "docs/literature/pycistarget/"
TOOLS = "tools/literature/pycistarget/"
RESOURCES = "src/main/resources/org/jlinalg/pycistarget/"


def verify_evidence(commit):
    require(re.fullmatch("[0-9a-f]{40}",commit or "") is not None,"Expected an immutable scientific commit")
    files = subprocess.check_output(["git","ls-tree","-r","--name-only",commit,"--",DOC,TOOLS,RESOURCES,
        "src/main/java/org/jlinalg/cli","src/test/java/org/jlinalg/cli"],cwd=ROOT,text=True,encoding="utf8").splitlines()
    files = [p for p in files if (p.startswith((DOC,TOOLS,RESOURCES)) or p.rsplit("/",1)[-1].startswith("PyCisTarget")
             or p.endswith("/JLinAlgCli.java")) and p.rsplit("/",1)[-1] not in
             {"CATALOG-SCOPE.json","REGISTRY.json","check_catalog.cjs"} and "CLEANUP" not in p]
    hashes = {p:hashlib.sha256(raw_git(commit,p)).hexdigest() for p in files}

    def read(name):
        return json.loads(raw_git(commit,DOC+name+".json"))

    article = read("ARTICLE-SOURCE")
    require(article["paper_id"]=="P008" and article["doi"]=="10.1038/s41586-025-09875-2"
            and article["reported_pycistarget_version"] is None and article["methods"]["index"]==89,
            "Article or reported version changed")
    calls = read("NOTEBOOK-CALLS")["notebooks"]
    require({n["tissue"] for n in calls}=={"Epithelium","Mesenchyme"} and len(calls)==2,"Missing study notebook")
    for n in calls:
        p = n["parameters"]
        require(n["collections"]==["Topics","DARs"] and n["embedded_output_count"]==0
                and p["ctx_auc_threshold"]==0.005 and p["ctx_nes_threshold"]==3 and p["ctx_rank_threshold"]==0.05
                and p["dem_log2fc_thr"]==0.5 and p["dem_motif_hit_thr"]==3 and p["dem_max_bg_regions"]==500
                and p["run_without_promoters"] and p["promoter_space"]==500
                and p["annotation"]==["Direct_annot","Orthology_annot"],"Notebook group or settings differed")
    local = read("LOCAL-VALIDATION")
    jar = local["jar_sha256"]
    require(local["status"]=="PASS" and local["local_tests"]>=9 and local["package_help_verified"]
            and not local["github_actions_used"] and local["worker_sha256"]==hashes[RESOURCES+"original.py"]
            and all(all(t[k]==0 for k in ("failures","errors","skipped")) for t in local["test_suites"]),
            "Local CLI qualification missing")
    mapping = read("MAP-VALIDATION")
    expected = {"epithelium":(59510,18,76491,1997),"mesenchyme":(76876,24,101792,2471)}
    require(mapping["status"]=="PASS" and mapping["jar_sha256"]==jar
            and mapping["comparison_source_sha256"]==hashes[TOOLS+"compare_mapping.py"],"Missing final mapping comparison")
    study = read("STUDY-VALIDATION")
    for tissue,want in expected.items():
        case=mapping["tissues"][tissue]
        require(case["database_regions"]==1837304 and case["all_pairs_and_multiplicities_match"]
                and tuple(case[k] for k in ("input_rows","region_sets","mapping_pairs","unmapped_rows"))==want,
                "Wrong upstream mapping for "+tissue)
        st=study["tissues"][tissue]
        require(st["packaged_intake_byte_identical"] and st["topics"]==want[1] and
                st["memberships"]==want[0] and st["mapped_pairs"]==want[2],"Study intake differed")
    refs=read("STUDY-REFERENCES")
    require(bool(refs["references"]) and all(r["full_byte_readback"] and r["generation"] for r in refs["references"]),
            "Unverified references")
    rc=refs["rank_coverage"]
    require(rc["complete_source_regions"]==1837304 and rc["all_motif_rows"]==5876 and rc["materialized_region_features"]==10003
            and refs["rank_guard"]["unmaterialized_official_region_rejected"],"Incomplete or unguarded ranks projection")
    archive=read("MAP-ARCHIVE")
    require(archive["full_member_readback"] and archive["total_mapping_pairs"]==178283
            and len(archive["members_sha256"])==7,"Private complete mapping archive differs")
    native=read("DEM-VALIDATION")
    require(native["status"]=="PASS" and native["jar_sha256"]==jar and
            set(native["human"])=={"epithelium","mesenchyme","epithelium_distal","mesenchyme_distal"},
            "Native DEM cases missing")
    eq=native["control_original"]["three-equalities"]
    require(eq["selected_motifs"]==1 and eq["matched_motif_region_hits"]==32 and eq["hit_ids_exact"],
            "Source equality-boundary results differ")
    for k,row in native["human"].items():
        require(row["motifs_tested"]==row["all_motif_numerical_rows_checked"]==5876 and
                row["full_scipy_comparison"]=="PASS" and row["selected_motif_ids_exact"] and row["hit_ids_exact"],
                "Incomplete native/original numerical comparison for "+k)
    require(native["human"]["epithelium"]["selected_motifs"]==20 and native["human"]["mesenchyme"]["selected_motifs"]==0,
            "Reported all-regions tissue outcomes differ")
    original=read("ORIGINAL-VALIDATION")
    equivalent=read("ORIGINAL-ENTRY-EQUIVALENCE")
    require(equivalent["status"]=="PASS" and equivalent["corrected_jar_sha256"]==jar
            and equivalent["original_case_jar_sha256"]==original["jar_sha256"]
            and equivalent["unchanged_entries"]>0 and len(equivalent["changed_entries"])>0
            and all(re.fullmatch(r"org/jlinalg/cli/PyCisTargetDem(?:\$[^/]*)?\.class",k) for k in equivalent["changed_entries"])
            and equivalent["unchanged_original_entry_points"][RESOURCES.removeprefix("src/main/resources/")+"original.py"]==local["worker_sha256"],
            "Original worker or production entry differs between the scientific JAR and corrected native JAR")
    runs=original["human_runs"]
    require({(r["tissue"],r["method"],r["region_mode"]) for r in runs}==
            {(t,m,mode) for t in expected for m in ("cistarget","dem") for mode in ("all","without-promoters")},
            "Original two-method and promoter control outcomes missing")
    require(len(runs)==8 and all(r["target"]=="Topic1" and r["packaged_exit"]==0 and
            bool(r["comparison"]["verified_fields"]) for r in runs),"Original analysis did not pass a declared comparison")
    require(original["status"]=="PASS" and original["final_control_jar_sha256"]==jar
            and original["source_commit"]=="8cd78f110f4eeeb38d8f7006a1100a13d636d984"
            and original["source_version"]=="1.0a2","Wrong original runtime or artifact")
    fields={"motifs","numerical enrichment","direct and orthology annotations","target-database mapping","motif hits","cistromes"}
    for method, count in (("cistarget",1),("dem",5)):
        result=original["release_original_controls"][method]
        require(result["enriched_motifs"]==count and result["largest_enrichment_absolute_difference"]==0
                and set(result["verified_fields"])==fields,"Original release controls differ for "+method)
    for run in runs:
        method, mode, tissue=run["method"],run["region_mode"],run["tissue"]
        cmp=run["comparison"]
        require(set(cmp["verified_fields"])==fields and cmp["largest_enrichment_absolute_difference"]==0
                and run["actual_jar_sha256"]==original["jar_sha256"],"Incomplete original comparison")
        if method=="cistarget":
            guard=refs["rank_guard"]["effective_foregrounds"][tissue][mode.replace("-","_")]
            require(guard["verified_subset_of_full_topic1"] and guard["all_motif_rows"]==5876
                    and guard["complete_source_regions"]==run["database_region_universe"]==1837304,
                    "Missing verified ranking coverage")
        else:
            evidence=native["human"][tissue if mode=="all" else tissue+"_distal"]
            require(evidence["selected_motifs"]==cmp["enriched_motifs"] and
                    evidence["shared_database_regions"]==run["shared_db_regions"],"Native/original tissue outcomes differ")
            if cmp["enriched_motifs"]==0:
                require(run["zero_enrichment_reported"] and cmp["motif-hits_rows"]==cmp["cistromes_rows"]==0,
                        "Empty result was not explicitly verified")
    require(study["jar_sha256"]==jar and local.get("shared_region_regression") and local["local_tests"]>=10,
            "Study intake or shared-membership regression used the wrong JAR")
    require([native["human"][key]["shared_database_regions"] for key in
            ("epithelium","mesenchyme","epithelium_distal","mesenchyme_distal")]==[0,0,1,4],
            "Shared mapped database regions were lost")
    detail=read("QUALIFIED-SCOPE")
    require(detail["jar_sha256"]==jar and detail["full_study_workflows_reproduced"] is False
            and detail["human_cases"]==len(runs),"Unscoped original analysis")
    paths={r["name"] for r in detail["receipts"]}
    require({"ORIGINAL-VALIDATION.json","DEM-VALIDATION.json","MAP-VALIDATION.json","STUDY-VALIDATION.json",
             "STUDY-REFERENCES.json","LOCAL-VALIDATION.json","ORIGINAL-ENTRY-EQUIVALENCE.json"}<=paths,"Missing named original or native evidence")
    for r in detail["receipts"]:
        require(hashes[DOC+r["name"]]==r["sha256"],"Changed receipt "+r["name"])
    return dict(scientific_commit=commit,jar_sha256=jar,article=article,files_sha256=hashes,
                qualified_scope=detail["qualified_scope"],summary=detail["summary"],
                native_commands=["pycistarget study","pycistarget map","pycistarget dem"],
                upstream_commands=["pycistarget original"],full_study_workflows_reproduced=False)
