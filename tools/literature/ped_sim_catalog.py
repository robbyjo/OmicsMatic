"""Publish the source-qualified human pedigree IBD simulator and the P078 marker-grid summary."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000,sys.getrecursionlimit()))
import dorothea_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
raw_git,sha,encode,frozen=prior.raw_git,prior.sha,prior.encode,prior.frozen
BASE="0fbae4873d6eec8eb97fed077d47ada107d3418f"
PACKAGE="1f59fef293b62ff0431b7ad400d0440c6c36b741"
STUDY="e6f2f26faa52e8b6ff505867eff838d724e6fc2a"
JAR="3263433912b219930296b8566bb7ad7c17e6ca926363bcb7e5dd96db14a3743c"
TOOL="ped-sim"
DIR,SCRIPTS="docs/literature/ped-sim/","tools/literature/ped-sim/"
GUIDE="literature/ped-sim/NATIVE.md"
REGISTRY,SCOPE,SOURCE=(DIR+n for n in ("REGISTRY.json","CATALOG-SCOPE.json","SOURCE-ROLES.json"))
NOTICE="ped-sim-notice"
ENTRY="src/main/java/org/jlinalg/cli/PedSimCli.java"
IDS=["P025","P078"]
NATIVE=["ped-sim simulate","ped-sim summarize"]
UPSTREAM=["ped-sim simulate-original"]
COMMANDS=NATIVE+UPSTREAM
STATUS="native-subset-validated"
ROLE_HASH={"P025":"c3b94123e44b0a1f07a2461aabdbf7c1b47d8fcd087a5831a81aa7f8ab4a4fe6",
           "P078":"36924aaeee1f59e10dd95ab1beaaf507cb1edee379056130e9a263f8947965dd"}
DETAIL=("Native Java simulates autosomal founder-haplotype inheritance with Poisson or sex-specific crossover "
        "interference, reports IBD1/IBD2, and applies the P078 marker-grid summary. The adapter runs original "
        "ped-sim 1.4 or 1.1.16. Both routes earn one scoped family credit.")
ACTION=("Use a compatible map and the ordered SNP grid for the study summary. Enable physical adjacency merging "
        "only for the full-sibling inputs. Native and original seeds give independent draws. For original runs, "
        "set PED_SIM_BIN or --ped-sim to the selected binary. The study-specific v54.1 HDF marker interiors remain unverified. Missing inputs or the unidentified supplementary "
        "v1.0.6 yield SKIP3. Correct malformed pedigrees, map units or unsupported options for FAIL2 and rerun "
        "in a new directory.")
NOTES={"P078":"P078 simulated segments for known relatives across six degrees and compared counts and genetic "
       "lengths with observed ancient pairs. Article v1.4, supplementary v1.0.6 and three saved v1.1.16 "
       "banners are distinct version evidence.",
       "P025":"P025 used simulated relationship distributions from P078 as a comparator for three "
       "background-adjusted ancient pairs. The figure caption cites P078. An independent run or version was not documented."}
RESULTS=("Both engines passed 130 analytic Poisson checks each over 11 pedigree classes. On 512 families "
         "per model, original and native simulations matched the expected endpoints for 45,056 parent–offspring "
         "chromosomes each and passed all eight full-sibling distribution checks across the two models. The "
         "three saved seeds recovered all nine worksheet fields for 201 P078 rows. The marker-filtered summaries matched the independent calculation for all 200 retained rows on both reconstructed grids.")


def totals():
    old=prior.totals()
    return dict(old,scoped_families=old["scoped_families"]+1,native=old["native"]+1,
                missing_labels=old["missing_labels"]-1,reviewed_uses=old["reviewed_uses"]+1,
                observations=old["observations"]+1)


def handover(previous):
    blocks=previous.decode().split("\n\n")
    for old,new in (("**399 tool families**","**400 tool families**"),("150 native","151 native"),
                    ("175 missing labels","174 missing labels"),("3,024","3,025"),
                    ("dorothea/REGISTRY.json","ped-sim/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Previous handover census differs")
        blocks[1]=blocks[1].replace(old,new)
    idx,=[i for i,b in enumerate(blocks) if b.startswith("**Next human genetics priority is ped-sim in P078.**")]
    blocked=blocks.pop(idx).split("MaxQuant (six papers)",1)[1]
    queue=("**Next human eQTL priority is APEX in P212.** The skeletal muscle study combined GTEx and FUSION "
           "cis-eQTL results from 1,002 people. Verify fixed-effect meta-analysis and conditional signals with "
           "the published lead variants, marginal and isolated summary statistics, and a public genotype panel "
           "for the study-specific covariance calculation. [Study and data](https://pmc.ncbi.nlm.nih.gov/articles/PMC12614742/) "
           "· [APEX meta-analysis](https://corbinq.github.io/apex/doc/mode_meta/). MaxQuant (six papers)"+blocked)
    idx,=[i for i,b in enumerate(blocks) if b.startswith("**Estimated time for the remaining 175")]
    blocks[idx]=blocks[idx].replace("175","174").replace("163 occur in one paper","162 occur in one paper").replace("2.7 weeks","2.6 weeks")
    additions=[DETAIL+" [Commands](ped-sim/NATIVE.md)",RESULTS+" At the tested figure tolerance, marker-filtered positions aligned with ink for 100 of 100 full siblings and the parent pair in P078. The worksheet positions aligned for 18 siblings and missed the parent. [Study evidence](ped-sim/PAPERS.md) · [Figure comparison](ped-sim/SEEDED-FIGURE.json)",ACTION,queue]
    return "\n\n".join(blocks[:2]+additions+blocks[2:]).encode()


def qualify_package():
    raw=frozen(PACKAGE,DIR+"BUILD.json")
    build=json.loads(raw)
    require(build["status"]=="PASS" and build["jar_sha256"]==JAR and build["java_release"]==17
            and not build["hosted_actions_used"] and build["public_commands"]==COMMANDS
            and build["total_tests"]==22 and len(build["packaged_class_sha256"])==22
            and len(build["packaged_entry_checks"])==15,"Native or adapter package differs")
    for name,digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE,name).replace(b"\r\n",b"\n"))==digest,"Tested source differs: "+name)
    return dict(evidence_commit=PACKAGE,evidence_sha256={"BUILD.json":sha(raw)},package_sha256=JAR,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)

def qualify_study():
    evidence={}
    def report(name):
        raw=raw_git(STUDY,DIR+name) if name.endswith(".md") else frozen(STUDY,DIR+name)
        evidence[name]=sha(raw)
        return json.loads(raw) if name.endswith(".json") else raw
    for name in ("NATIVE.md","PAPERS.md","ORIGINAL.md"):
        report(name)
    roles=report("SOURCE-ROLES.json")
    p,q=roles["papers"]["P078"],roles["papers"]["P025"]
    require(roles["screened_articles"]==250 and roles["direct"]==IDS and set(roles["full_text_candidates"])==set(IDS)
            and all(roles["papers"][pid]["primary"]["sha256"]==pin for pid,pin in ROLE_HASH.items())
            and p["article_code_availability"]=="v1.4" and p["supplementary_note_8"]=="v1.0.6"
            and p["saved_logs_parent_av5_sib"]=="v1.1.16" and p["whole_study_executable_version"] is None
            and q["reference"]=="CR26/P078" and not q["independent_run_documented"] and q["reported_version"] is None
            and q["primary"]["jats_xpath"]==".//fig[@id='Fig6']/caption/p","Paper role or version changed")
    original=report("ORIGINAL-QUALIFICATION.json")
    models=report("ORIGINAL-NATIVE-MODELS.json")
    require(original["jar_sha256"]==models["jar_sha256"]==JAR and models["status"]=="PASS"
            and models["families_per_implementation_per_model"]==512 and models["bonferroni_tests"]==8,"Original/Java controls differ")
    comparisons=original["comparisons"]
    require({(r["release"],r["mode"]) for r in comparisons}==
            {(v,m) for v in ("1.4","1.1.16") for m in ("poisson","interference","fixed","inbreeding","genotype")}
            and all(r["original_segment_summary_verified"] and "simulation.seg" in r["exact_scientific_outputs"] for r in comparisons),
            "Original direct versus adapter scientific file comparisons differ")
    for val in models["results"].values():
        require(val["original_qualified_parent_offspring_chromosomes"]==val["native_qualified_parent_offspring_chromosomes"]==45056
                and len(val["family_metrics"])==4 and all(m["mean_check_pass"] and m["distribution_check_pass"]
                for m in val["family_metrics"].values()),"Nuclear-family model agreement changed")
    for filename in ("THEORY-NATIVE.json","THEORY-UPSTREAM.json"):
        t=report(filename)
        require(t["total"]==130 and not t["failed"] and t["replicates_per_class"]==2000 and len(t["checks"])==11
                and (filename!="THEORY-NATIVE.json" or t["executable_sha256"]==JAR),"Finite-chromosome IBD controls changed")
    figs=report("STUDY-FIGURES.json")
    require(figs["status"]=="PASS" and figs["distinct_pairs"]==901 and figs["sheet"]=="Table2_3b"
            and len(figs["class_summary"])==10 and len(figs["simulator_stdout"])==3,"Worksheet or source figure differs")
    refs=report("ORIGINAL-REFERENCES.json")
    require(refs["map_marker_rows"]==833776 and len(refs["objects"])==3 and all(r["full_readback"] for r in refs["objects"]),
            "Original reference restore coverage changed")
    for item in IDS:
        refs=report(item+"-REFERENCES.json")
        require(refs["status"]=="PASS" and all(r["full_generation_readback_verified"] and r["bytes"]>0
                for r in refs["objects"].values()),"Paper reference restore coverage differs")
    report("INHERITANCE.md");report("STUDY-REPLAY.md")
    for filename,version in (("RUN-14.json","1.4"),("RUN-1116.json","1.1.16")):
        run=report(filename)
        require(run["upstream_version"]==version and set(run["simulations"])=={"parent","sib","av5"}
                and [run["simulations"][k]["seed"] for k in ("parent","sib","av5")]==[3075670188,3038461378,1933301268],
                "Original release or three saved seeds differ")
    alternate=report("MARKER-GRID.json")
    grid=report("ORIGINAL-MARKER-GRID.json")
    require(alternate["positions"]==1100313 and grid["rows"]==1094857 and grid["saved_endpoints_within_precision"]==44
            and grid["duplicate_position_occurrences_retained"]==4406,"Marker reconstructions differ")
    for filename,grid_hash,filtered_matches in (("SEED-COMPARISON-HISTORICAL.json",grid["grid_sha256"],54),
                                               ("SEED-FILTER-POSITIONS.json",alternate["grid_sha256"],57)):
        compare=report(filename);families=compare["relationships"]
        require(compare["marker_grid_sha256"]==grid_hash and len(compare["nine_fields"])==9
                and compare["source_workbook_sha256"]==figs["input_sha256"]["41588_2023_1582_MOESM6_ESM.xlsx"],
                "Workbook or marker input differs")
        for name,n,present,filtered in (("sib",100,100,0),("av5",100,99,filtered_matches),("parent",1,1,0)):
            study=families[name];raw=study["raw_against_workbook"];java=study["packaged_against_independent_marker_filter"]
            require(raw["rows"]==raw["all_fields_match"]==n and java["rows"]==java["all_fields_match"]==present
                    and study["marker_filtered_against_workbook"]["all_fields_match"]==filtered,
                    "Workbook or marker-filtered comparison differs: "+name)
        require(families["parent"]["saved_filtered_parent"]["matched"] and
                families["parent"]["saved_filtered_parent"]["observed"]["n_IBD>12"]==20,
                "Saved notebook filtered parent comparison changed")
    return dict(evidence_commit=STUDY,evidence_sha256=evidence,package_sha256=JAR),roles


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Starting catalog census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=qualify_package()
    record["study_evidence"],roles=qualify_study()
    audit=runpy.run_path(str(ROOT/SCRIPTS/"study_roles.py"))["screen"]
    require(audit(cache)==roles,"Whole-corpus source audit differs")
    item,=[t for t in tools if t["id"]==TOOL]
    provider,=[t for t in registry if t["id"]==TOOL]
    require(item["papers"]==["P078"] and item["implementation_status"]==provider["current_coverage"]=="missing",
            "Starting paper attribution or coverage differs")
    methods={}
    for paper in (p for p in papers if p["paper_id"] in IDS):
        pid=paper["paper_id"];role=roles["papers"][pid];passage=role["primary"]
        if pid=="P078":
            use,=[r for r in paper["tools"] if r["tool_id"]==TOOL]
            review,=[r for r in ledger["reviews"] if r["tool_id"]==TOOL and r["pmcid"]==paper["pmcid"]]
            require(use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==ROLE_HASH[pid]
                    and use["evidence_paragraph_index"]==passage["index"]==14,"Existing P078 row changed")
        else:
            require(not any(r["tool_id"]==TOOL for r in paper["tools"]),"P025 observation already present")
            common=dict(tool_id=TOOL,analysis_role="Compare empirical ancient IBD against simulated relationships",
                        use_summary="P025 compared three ancient pairs with simulated relatives from P078 after adjusting observed sharing for expected background IBD.",
                        evidence_paragraph_index=None,evidence_paragraph_sha256=passage["sha256"],evidence_section=passage["section"],
                        evidence_locator=paper["fulltext_url"]+"#Fig6",evidence_jats_xpath=passage["jats_xpath"],
                        evidence_source_kind="primary-jats-figure-caption",matched_text="Ped-sim",version_reported_near_name=None,
                        usage_context="published-simulation-reference")
            use=dict(common,tool="ped-sim",extraction_score=None,evidence_selection="individually-reviewed-figure-caption",
                     review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open")
            review=dict(common,pmcid=paper["pmcid"],doi=paper["doi"])
            paper["tools"].append(use);ledger["reviews"].append(review)
        for row in (use,review):
            row.update(implementation_scope_note=NOTES[pid],source_role_qualification=dict(
                    record=SOURCE,source_role=role["role"],article_reported_version=role.get("article_code_availability"),
                    saved_notebook_version=role.get("saved_logs_parent_av5_sib"),supplementary_version=role.get("supplementary_note_8"),
                    independent_run_documented=(pid=="P078")))
        methods[pid]={"use_summary":use["use_summary"],"primary":dict(passage,paragraph_index=passage["index"])}
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                validation_note=ACTION,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,
                current_qualification=SCOPE,public_CLI_available=True,project_adapter_available=True,
                global_CLI_dispatch_available=True,current_documentation="docs/"+GUIDE,papers=IDS,paper_count=2,
                source_role_qualification=SOURCE,source_roles_reviewed=2,paper_role_coverage=NOTES,new_scoped_integration_credit=1,
                new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    frequencies=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(frequencies=={1:162,2:6,3:3,4:1,5:1,6:1},"Missing tool frequency changed")
    summary.update(current_effective_registry=REGISTRY,ped_sim_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                               including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Updated census differs")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);rows_before=old["reviews"] if path==META[7] else old
        require([r for r in rows if r[key]!=TOOL]==[r for r in rows_before if r[key]!=TOOL],"Unrelated catalog row changed")
    def unrelated(rows):
        return [dict(p,tools=[t for t in p["tools"] if t["tool_id"]!=TOOL]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper data changed")
    record.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=IDS,new_observations=1,
                  newly_reviewed_paper_uses=["P025"],missing_labels_by_paper_count=frequencies,implementation_scope=DETAIL,
                  required_actions=ACTION,paper_notes=NOTES,covered_families=[TOOL],qualified_family_credit=1,
                  new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(v) for p,v in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("Simulated IBD sharing in ancient human relatives",census,DETAIL+" "+RESULTS,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,methods)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
