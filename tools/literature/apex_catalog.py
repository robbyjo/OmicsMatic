"""Qualify P212 APEX cis-eQTL meta-analysis and its separately named Apex2R isolation helper."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000,sys.getrecursionlimit()))
import ped_sim_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
raw_git,sha,encode,frozen=prior.raw_git,prior.sha,prior.encode,prior.frozen
BASE="13e80a2fbe5220d1c05389efa91399f58999bb24"
PACKAGE="578ed9ca8efe88f1d9ada7b335bd6a7190a07b4a"
STUDY="e7a03b5006ce9a3fca123ae27bfb589584517914"
JAR="5b306d9eccbad14aecc2bac460e6943dc56e8b4ebe615c5f71963c260e1783dc"
DIR,SCRIPTS="docs/literature/apex/","tools/literature/apex/"
GUIDE="literature/apex/NATIVE.md"
REGISTRY,SCOPE,SOURCE=(DIR+n for n in ("REGISTRY.json","CATALOG-SCOPE.json","SOURCE-ROLES.json"))
NOTICE="apex-notice"
IDS=("apex","apex2r")
PAPER="P212"
PINS={"apex":"1ef04c91da4e55fe4f79dbae256900aae409c1d011cf5e3cb405ba602ba104dd",
      "apex2r":"6753def5145ef285aed613dc5b06667e690501a7b7dd33bfefa7daabe3fe7a49"}
NATIVE=["apex-qtl marginal","apex-qtl stepwise"]
ORIGINAL=["apex-qtl "+op for op in ("import-original","cohort-original","store-original","cis-original","marginal-original","stepwise-original")]
ISOLATE=["apex2r isolate-original"]
CMD={"apex":NATIVE+ORIGINAL,"apex2r":ISOLATE}
STATUS={"apex":"native-subset-validated","apex2r":"upstream-adapter-validated"}
ENTRY={"apex":"src/main/java/org/jlinalg/cli/ApexQtlCli.java","apex2r":"src/main/java/org/jlinalg/cli/Apex2rCli.java"}
DOC={"apex":GUIDE,"apex2r":"literature/apex/APEX2R.md"}
NOTES={"apex":"APEX mapped cis-eQTLs in two skeletal-muscle cohorts, combined cohort results by fixed effects and selected conditionally distinct signals.",
       "apex2r":"Apex2R produced conditionally isolated statistics for each lead in multisignal genes by conditioning on every other selected lead. The paper did not report the helper model or release."}
SCOPE_TEXT={"apex":"Native Java fits fixed-effect cis-eQTL meta-analysis and homogeneous stepwise models from allele-aligned scores and genotype covariances. The source-format adapters decode original cohort stores and run upstream cohort and meta-analysis operations.",
            "apex2r":"The adapter runs the study-cited Apex2R helper to isolate signals using all-but-one conditioning in a homogeneous or heterogeneous model, preserving its singular and nonfinite results."}
ACTION=("For native analysis, provide matching genome builds, ALT-oriented scores, residual units and a complete covariance triangle. "
        "Check covariance-qc.tsv and WARNINGS.md for precision issues on decoded original stores. For Apex2R, restore the pinned R sources, R packages, "
        "compiler and liblzma, then supply complete cohort stores and the selected variants. Restore missing prerequisites for SKIP3 "
        "and correct invalid inputs or alleles for FAIL2. P212's individual-level records and complete cohort stores are unavailable for replay.")
RESULTS="On 445 public GEUVADIS donors, Java matched individual-level regressions for all 797 marginal tests and 13 ordered signals in both raw and standardized expression units. With the original compressed stores, Java retained eight terminal markers omitted by upstream meta-analysis and matched all 789 shared rows and 13 ordered signals. Both Apex2R models matched all seven returned fields for each of 680 conditional rows. P212 released 18,818 lead records for 12,283 skeletal-muscle eGenes. Twelve final joint P-values were missing and three exceeded the entry threshold."


def totals():
    old=prior.totals()
    return dict(old,named_labels=old["named_labels"]+1,provider_definitions=old["provider_definitions"]+1,
                observations=old["observations"]+1,reviewed_uses=old["reviewed_uses"]+1,
                native=old["native"]+1,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+2,
                missing_labels=old["missing_labels"]-1)


def handover(previous):
    blocks=previous.decode().split("\n\n")
    for old,new in (("**400 tool families**","**402 tool families**"),("151 native","152 native"),("249 upstream","250 upstream"),
                    ("3,025","3,026"),("595 named tools","596 named tools"),("174 missing labels","173 missing labels"),
                    ("ped-sim/REGISTRY.json","apex/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Previous handover census differs")
        blocks[1]=blocks[1].replace(old,new)
    idx,=[i for i,b in enumerate(blocks) if b.startswith("**Next human eQTL priority is APEX")]
    blocked=blocks.pop(idx).split("MaxQuant (six papers)",1)[1]
    queue=("**Next human GWAS priority is TEMR in P177.** The study applied trans-ethnic Mendelian randomization to 16 biomarkers and five "
           "disease outcomes. Qualify the cross-ancestry model from the public GWAS inputs and released study results. "
           "[Study methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739928/). MaxQuant (six papers)"+blocked)
    idx,=[i for i,b in enumerate(blocks) if b.startswith("**Estimated time for the remaining 174")]
    blocks[idx]=blocks[idx].replace("174","173").replace("162 occur in one paper","161 occur in one paper").replace("6.6 weeks","6.5 weeks")
    paragraphs=[SCOPE_TEXT["apex"]+" [Commands](apex/NATIVE.md)",SCOPE_TEXT["apex2r"]+" [Apex2R](apex/APEX2R.md)",
                RESULTS+" [P212 results](apex/PAPERS.md) · [Independent regressions](apex/GEUVADIS.md)",ACTION,queue]
    return "\n\n".join(blocks[:2]+paragraphs+blocks[2:]).encode()


def qualify_package():
    raw=frozen(PACKAGE,DIR+"BUILD.json");build=json.loads(raw)
    require(build["status"]=="PASS" and build["jar_sha256"]==JAR and build["java_release"]==17
            and not build["hosted_actions_used"] and build["public_commands"]==NATIVE+ORIGINAL+ISOLATE
            and build["total_tests"]>=25 and len(build["packaged_entry_checks"])>=24,"Packaged qualification differs")
    for name,digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE,name).replace(b"\r\n",b"\n"))==digest,"Tested source differs: "+name)
    return dict(evidence_commit=PACKAGE,evidence_sha256={"BUILD.json":sha(raw)},package_sha256=JAR,public_commands=CMD)


def qualify_study():
    evidence={}
    def report(name):
        data=raw_git(STUDY,DIR+name)
        evidence[name]=sha(data)
        return json.loads(data) if name.endswith(".json") else data
    for name in ("NATIVE.md","PAPERS.md","ORIGINAL.md","APEX2R.md","GEUVADIS.md"):
        report(name)
    source=report("SOURCE-ROLES.json");role=source["papers"][PAPER]
    require(source["screened"]==250 and source["direct"]==[PAPER] and
            role["primary"]["sha256"]==PINS["apex"] and role["apex2r"]["primary"]["sha256"]==PINS["apex2r"] and
            not role["apex2r"]["helper_model_reported"] and role["subjects"]=={"FUSION":296,"GTEx_v8":706}
            and role["selection_threshold"]==1e-5 and role["reported_apex_version"] is None,"P212 source roles differ")
    release=report("STUDY-COMPARISON.json")
    require(release["gene_signals"]==18818 and release["eGenes"]==12283 and release["final_joint_p_above_selection_threshold"]==3
            and release["final_joint_p_missing"]==12 and release["published_comparisons"]["marginal"]["same_effect_allele"]==18818,
            "Published joint or marginal summary comparison differs")
    require(report("STUDY-REFERENCES.json")["complete_exact_generation_readback"],"Study archive readback missing")
    report("STUDY-EXTRACTION.json");report("GEUVADIS-INPUTS.json")
    for year in ("2021","2023"):
        engine=report("GEUVADIS-ORIGINAL-"+year+".json")
        require(engine["individual_score_records"]==1594 and all(c["raw_cis_rows"]==797 for c in engine["cohort"].values())
                and all(v["comparison"]["standardized"]["within_tolerance"]==789 for v in engine["marginal"].values()),
                "Independent individual-level regression comparison differs: "+year)
    for year in ("2021","2023"):
        qualified=report("ORIGINAL-"+year+"-QUALIFICATION.json")
        require(qualified["packaged_jar_sha256"]==JAR and qualified["scientific_comparisons_passed"]==29
                and len(qualified["missing_shared_terminal_variants"])==8 and qualified["common_cis_rows"]==797
                and qualified["modes"]["ivw1"]["rows"]==789 and qualified["modes"]["forward"]["rows"]==13,
                "Source-format execution comparison differs: "+year)
    for name in ("ORIGINAL-FIXTURES.json","ORIGINAL-OPTIONS.json"):
        require(report(name)["packaged_jar_sha256"]==JAR,"Original control used another package")
    isolated=report("APEX2R-ORIGINAL.json")
    decoded=isolated["import"]
    require(isolated["jar_sha256"]==JAR and decoded["score_rows"]==560 and decoded["off_diagonal_covariances"]==26816
            and decoded["max_absolute_difference_against_direct_original"]==0 and set(isolated["isolated"])=={"homogeneous","heterogeneous"},
            "Apex2R original helper or sufficient-statistic import changed")
    for m in isolated["isolated"].values():
        require(m["run_status"]["exit_code"]==0 and m["warned_about_sentinel"] and m["keyed_rows"]==680 and m["held_out_signals"]==8
                and len(m["exact_numeric_fields"])==7 and max(m["max_absolute_difference"].values())==0,
                "Isolation estimates, original sentinels or direct comparison changed")
    models={}
    for name in ("RAW","STANDARDIZED","FLIP"):
        runs=report("GEUVADIS-NATIVE-"+name+".json")
        require(runs["jar_sha256"]==JAR and bool(runs["changed_orientation_fields"])==(name=="FLIP"),
                "Full-precision package or allele orientation control differs")
        models[name]=runs["models"]
        for op,m in runs["models"].items():
            require(m["marginal"]["rows"]==797 and m["marginal"]["within_tolerance"],"Marginal R estimates differ")
            if op.startswith("step"):
                require(m["joint"]["rows"]==13 and m["joint"]["within_tolerance"] and m["df_matches"] and not m["different_variant_ids"],
                        "Selected variants, joint estimates or degrees of freedom differ")
    require(models["FLIP"]==models["STANDARDIZED"],"Allele-reversed model output differs")
    imported=report("GEUVADIS-IMPORT.json");results=imported["comparisons"]
    require(imported["jar_sha256"]==JAR and imported["imported_scores"]==1594 and imported["imported_off_diagonals"]==84246
            and all(v["within_tolerance"] and max(v["max_abs_beta_se_log10p"])<5e-7 for v in results.values())
            and all(results[k]["compared_rows"]==789 and results[k]["native_rows"]==797 and results[k]["extra_terminal_markers"]==8 for k in ("ivw0","ivw1"))
            and all(results[k]["exact_variant_matches"]==13 for k in ("step","step-back")),"Converted original score/covariance fit differs")
    qc=report("GEUVADIS-COVARIANCE-QC.tsv").decode().splitlines()[1:]
    pairs=report("GEUVADIS-COVARIANCE-DISCREPANCIES.tsv").decode().splitlines()[1:]
    require(len(qc)==16 and sum(r.endswith("INCONSISTENT") for r in qc)==7 and len(pairs)==23
            and all(abs(float(r.split("\t")[-1]))>1 for r in pairs),"Original-store covariance precision audit differs")
    return dict(evidence_commit=STUDY,evidence_sha256=evidence,package_sha256=JAR),source


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Starting catalog census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scope=qualify_package()
    scope["study_evidence"],source=qualify_study()
    screen=runpy.run_path(str(ROOT/SCRIPTS/"study_roles.py"))["screen"]
    require(screen(cache)==source,"Whole-corpus source audit differs")
    paper,=[p for p in papers if p["paper_id"]==PAPER]
    role=source["papers"][PAPER]
    apex,=[t for t in tools if t["id"]=="apex"]
    main_provider,=[t for t in registry if t["id"]=="apex"]
    require(apex["papers"]==[PAPER] and apex["implementation_status"]==main_provider["current_coverage"]=="missing" and
            not any(t["id"]=="apex2r" for t in tools+registry),"Existing APEX or Apex2R definition changed")
    for row in (main_provider,apex):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    helper_provider=dict(id="apex2r",name="Apex2R",pattern=r"(?<![A-Za-z0-9_])Apex2R(?![A-Za-z0-9_])",
                         role="Conditionally isolated cis-eQTL summary statistics from cohort covariance stores")
    registry.append(helper_provider)
    helper=dict(helper_provider,paper_count=1,papers=[PAPER])
    tools.append(helper)
    groups=[]
    families={}
    for tid,provider,item,passage in (("apex",main_provider,apex,role["primary"]),
                                  ("apex2r",helper_provider,helper,role["apex2r"]["primary"])):
        if tid=="apex":
            use,=[r for r in paper["tools"] if r["tool_id"]==tid]
            review,=[r for r in ledger["reviews"] if r["tool_id"]==tid and r["pmcid"]==paper["pmcid"]]
            require(use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==PINS[tid]
                    and use["evidence_paragraph_index"]==passage["index"]==12,"Existing APEX observation changed")
            original_summary=use["use_summary"]
            for row in (use,review):
                row["previous_use_summary"]=original_summary
                row["use_summary"]=("APEX mapped eQTLs separately in GTEx and FUSION muscle, using eGene counts to select 40 and 20 PEER factors, respectively. "
                                    "It combined the studies and identified distinct signals using fixed-effect stepwise conditional analysis at P ≤ 10⁻⁵.")
        else:
            require(not any(r["tool_id"]==tid for r in paper["tools"]),"Apex2R observation already present")
            common=dict(tool_id=tid,analysis_role=provider["role"],use_summary=NOTES[tid],evidence_paragraph_index=passage["index"],
                        evidence_paragraph_sha256=passage["sha256"],evidence_section=passage["section"],matched_text="Apex2R",
                        evidence_locator=paper["fulltext_url"]+" (section: "+passage["section"]+")",
                        version_reported_near_name=None,usage_context="analysis-method-description")
            use=dict(common,tool="Apex2R",extraction_score=None,evidence_selection="individually-reviewed-paragraph",
                     review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open")
            review=dict(common,pmcid=paper["pmcid"],doi=paper["doi"])
            paper["tools"].append(use);ledger["reviews"].append(review)
        for row in (use,review):
            row.update(implementation_scope_note=NOTES[tid],source_role_qualification=dict(
                    record=SOURCE,source_role=NOTES[tid],article_reported_version=None,release_arguments_reported=False))
        provider.update(current_coverage=STATUS[tid],existing_source=ENTRY[tid],coverage_note=SCOPE_TEXT[tid])
        item.update(provider,implementation_status=STATUS[tid],implementation_source=ENTRY[tid],implementation_scope=SCOPE_TEXT[tid],
                    validation_note=ACTION,public_commands=CMD[tid],native_commands=NATIVE if tid=="apex" else [],
                    upstream_commands=ORIGINAL if tid=="apex" else ISOLATE,current_qualification=SCOPE,
                    public_CLI_available=True,project_adapter_available=True,global_CLI_dispatch_available=True,
                    current_documentation="docs/"+DOC[tid],source_role_qualification=SOURCE,
                    source_roles_reviewed=1,paper_role_coverage={PAPER:NOTES[tid]},new_scoped_integration_credit=1,
                    new_native_family_credit=int(tid=="apex"),new_upstream_family_credit=int(tid=="apex2r"))
        families[tid]=dict(applied_papers=[PAPER],status=STATUS[tid],native_commands=item["native_commands"],
                           upstream_commands=item["upstream_commands"],public_commands=CMD[tid],
                           paper_role_paths={PAPER:([] if tid=="apex" else ["apex2r"])},
                           current_documentation=item["current_documentation"],qualified_family_credit=1,implementation_scope=SCOPE_TEXT[tid])
        groups.append((item,{PAPER:{"use_summary":use["use_summary"],"primary":dict(passage,paragraph_index=passage["index"])}}))
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    freq=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(freq=={1:161,2:6,3:3,4:1,5:1,6:1},"Missing tool frequency changed")
    summary.update(current_effective_registry=REGISTRY,apex_scope=SCOPE,implementation_status_counts=dict(counts),
                   distinct_named_tools=n["named_labels"],reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                               including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Updated catalog, review or registry census differs")
    for rows,key,path in ((tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])):
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([r for r in rows if r[key] not in IDS]==[r for r in old if r[key] not in IDS],"Unrelated catalog row changed")
    def unrelated(records):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"] not in IDS]) for p in records]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper data changed")
    scope.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status={"apex":"missing","apex2r":"unlisted"},
                 applied_papers=[PAPER],newly_reviewed_paper_uses=[[PAPER,"apex2r"]],new_observations=1,
                 missing_labels_by_paper_count=freq,implementation_scope=SCOPE_TEXT,required_actions=ACTION,
                 paper_notes=NOTES,family_qualifications=families,covered_families=IDS,qualified_family_credit=2,new_native_family_credit=1,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("Skeletal-muscle cis-eQTL meta-analysis and conditional signal isolation",census,
            SCOPE_TEXT["apex"]+" "+SCOPE_TEXT["apex2r"]+" "+RESULTS,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    # Each family keeps its own command guide in the current notices and the catalog documents.
    for p in META[3:7]:
        anchor=b"[Command and comparison results](../../"+GUIDE.encode()+b")"
        require(after[p].count(anchor)==1,"APEX command link differs in "+p)
        after[p]=after[p].replace(anchor,b"[APEX commands and comparison](../../"+GUIDE.encode()+
                ") · [Apex2R commands and comparison](../../".encode()+DOC["apex2r"].encode()+b")")
    for p in META[8:]:
        content=after[p].decode()
        leader,sep,tail=content.partition('<aside id="'+NOTICE+'"')
        current,end,later=tail.partition("</aside>")
        href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/"
        first='<a href="'+href+GUIDE+'">Command and study roles</a>'
        require(sep and end and current.count(first)==1,"Current APEX guide link differs in "+p)
        links='<a href="'+href+GUIDE+'">APEX commands and study roles</a> · <a href="'+href+DOC["apex2r"]+'">Apex2R commands and study roles</a>'
        after[p]=(leader+sep+current.replace(first,links)+end+later).encode()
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
