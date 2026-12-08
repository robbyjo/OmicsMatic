"""Qualify STAR-Fusion discovery, FFPM and the independently tested FusionInspector stage."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(sys.getrecursionlimit(),3000))

import isoquant_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "b933025b126b4b631d847d0ebb6929f1b2821821"
SCIENCE = "9849c2723972e4bb93afba78326dc16e752b94d2"
DIR = "docs/literature/star-fusion/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/star-fusion/README.md", "src/main/java/org/jlinalg/cli/StarFusionCli.java"
NOTICE = "star-fusion-notice"
NATIVE = ["star-fusion assign","star-fusion ffpm","star-fusion filter-ffpm","star-fusion carriers"]
UPSTREAM = ["star-fusion original"]
COMMANDS = NATIVE + UPSTREAM
INSPECTOR = True
FAMILIES = ["star-fusion","fusioninspector"] if INSPECTOR else ["star-fusion"]
PAPERS = ["P227"]
METHODS = {"star-fusion":"P227 screened whole-blood RNA with STAR-Fusion 1.10.1 to find candidate fusion transcripts.","fusioninspector":"P227 used FusionInspector to re-evaluate selected candidate fusions in a separate validation stage."}
NOTES = {"star-fusion":"P227's released notebooks record 12 discovery gene pairs and 10 high-evidence pairs. The individual-level INTERVAL read and call files needed for an exact cohort rerun are controlled.",
         "fusioninspector":"P227 did not report a FusionInspector version. The current workflow checks the bundled FusionInspector 2.6.0 validation products and the stage outcome."}
DETAILS = {"star-fusion":"STAR-Fusion identifies junctions in RNA reads using STAR and a matching CTAT reference. The adapter runs release 1.10.1. Java estimates fragment support, calculates and filters FFPM, and compares carrier evidence.",
           "fusioninspector":"FusionInspector checks candidate transcripts against read evidence. Use star-fusion original --inspector validate or --inspector inspect with matching reads and the CTAT library."}
DETAIL = DETAILS["star-fusion"] + (" " + DETAILS["fusioninspector"] if INSPECTOR else "")
OVERVIEW = ("In the measured MCF7 positive control, each original FusionInspector mode retained 15 of the 16 discovery candidates. " if INSPECTOR else "") + "The deposited v1.5 and v1.9.1 calls recovered 40 and 42 of 53 experimentally validated gene pairs. Native expression filtering matched all 13,128 threshold decisions across 60 human cell lines, and native FFPM matched all 2,326 v1.9.1 values with the original library depths."
ACTION = "Supply the actual library fragment count or STAR's final # Nreads record for FFPM. A nominal 20 million fragments gave wrong values in all four experimental breast libraries. Keep the original candidate set and single-sample unabridged read lists for EM. Re-estimating on filtered subsets changed four stored support estimates in two cell lines. Match the assembly and CTAT annotation when comparing breakpoints. Check the validator outcome for empty discovery inputs and for completed assays with zero supported candidates. Use the qualified igv-reports 1.0.2 for HTML output. Supply Trinity for optional de novo reconstruction. SKIP3 identifies missing inputs or software. FAIL2 identifies invalid inputs or failed analysis."
NEXT = ("**Next executable priority is CIRI2 and CIRIquant (P183).** P183 used CIRI2 to detect endogenous circular RNA and CIRIquant to quantify back-splice junctions in human cortex. The authors report 23,548 circRNAs. The CIRIquant methods paper provides measured RNA-seq and quantitative RT-PCR comparisons. [P183](https://doi.org/10.1016/j.ajhg.2025.11.012) · [Original CIRIquant](https://github.com/bioinfo-biols/CIRIquant) · [Measured benchmark](https://doi.org/10.1038/s41467-019-13840-9)" if INSPECTOR else
        "**Next executable priority is FusionInspector (P227).** This distinct candidate-validation operation has authentic released tables and matched DNA support for independent checks. [P227](https://doi.org/10.1016/j.ajhg.2024.06.017) · [Measured calls](https://doi.org/10.5281/zenodo.13363154) · [FusionInspector](https://github.com/FusionInspector/FusionInspector)")


def totals():
    old=prior.totals();gain=len(FAMILIES)
    return dict(old,upstream=old["upstream"]+gain,scoped_families=old["scoped_families"]+gain,missing_labels=old["missing_labels"]-gain)


def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("isoquant/REGISTRY.json","star-fusion/REGISTRY.json")
    headline=[f'**{n["scoped_families"]} tool families**',"132 native Java families",f'{n["upstream"]} upstream integrations',f'{n["missing_labels"]} missing labels',"3,011 cataloged paper–tool observations","[Effective registry](star-fusion/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is STAR-Fusion")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 188 ")]
    eta=old_eta;m=n["missing_labels"]
    for a,b in [("remaining 188 named tools",f"remaining {m} named tools"),("fixed list of 188 in about 2.8",f"fixed list of {m} in about {m/66:.1f}"),("1.8–6.3 weeks",f"{m/103:.1f}–{m/30:.1f} weeks"),("equivalent to 7.1 weeks",f"equivalent to {m/26.5:.1f} weeks"),("Of the 188 outstanding labels on December 8, 175",f"Of the {m} outstanding labels on December 8, {175-len(FAMILIES)}")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](star-fusion/README.md)",OVERVIEW+" "+" ".join(NOTES[k] for k in FAMILIES)+" [Study roles](star-fusion/PAPERS.md) · [Independent benchmark](star-fusion/REVIEW.md) · [Experimentally validated fusions and DNA evidence](star-fusion/REVIEW-PUBLISHED.json)",ACTION,NEXT,*queue,eta,*history]).encode()




def qualify():
    files=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in files if p.endswith((".md",".json",".tsv")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","REVIEW.md","ORIGINAL.md","BUILD.json","SOURCE-ROLES.json",
              "REVIEW-PUBLISHED.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json","REVIEW-ORIGINAL.json","REVIEW-COMPARISON.json","REVIEW-FINAL.json",
              "STUDY-PUBLICATION.json","STUDY-CARRIERS.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","ORIGINAL-RESTORE.json","ORIGINAL-RETENTION.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","NATIVE-RETENTION.json","NATIVE-COMPARISON.json"}
    require(required.issubset(names),"Missing required frozen evidence "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Scientific evidence differs: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];code=build["implementation_commit"];jar=build["jar_sha256"]
    require(build["status"]=="PASS" and build["tests_passed"]==11 and build["jar_bytes"]>0,"Released build is missing")
    for name,digest in build["source_sha256"].items():
        require(sha(raw_git(code,"src/main/java/org/jlinalg/cli/"+name+".java").replace(b"\r\n",b"\n"))==digest,"Java source changed: "+name)
    roles=reports["SOURCE-ROLES.json"]
    require(roles["articles"]==250 and set(roles["source_roles"])=={"P227"} and set(roles["source_roles"]["P227"]["tool_roles"])=={"STAR-Fusion","FusionInspector"} and roles["source_roles"]["P227"]["method_references"]==["bib56","bib57"],"Original study and source-role audit mismatch")
    study=reports["STUDY-PUBLICATION.json"]; carriers=reports["STUDY-CARRIERS.json"]
    require(study["status"]=="PASS_PUBLISHED_OUTPUT_AUDIT" and [study["published"][k] for k in ["discovery_pairs","high_pairs","low_pairs"]]==[12,10,2],"Published study numbers differ")
    require(carriers["jar_sha256"]==jar and carriers["status"]=="PASS_EXTERNAL_OBSERVED_CALL_TABLES" and carriers["matched_output_rows"]==dict(events=167,variants=110,pairs=52),"External carrier evidence missing")
    require(reports["STUDY-PRIVATE-RETENTION.json"]["full_member_sha256_readback"],"Study custody is incomplete")
    base,final,original=[reports["REVIEW-"+s+".json"] for s in ("COMPARISON","FINAL","ORIGINAL")]
    require(build["previous_qualified_jar_sha256"]==base["jar_sha256"]==final["initial_jar_sha256"] and final["jar_sha256"]==jar and build["changed_packaged_classes"]==["org/jlinalg/cli/StarFusionOriginal.class"],"Measured release identities changed")
    require(final["profiles"]==base["profiles"]==original["profiles"] and final["all_initial_profile_results_identical"] and final["all_original_fields_equal"],"Original and release outcomes differ")
    for r in (base,final):
        require(r["source_native_filter_profiles"]==360 and r["source_native_ffpm_profiles"]==60 and r["threshold_tests"]==13128 and r["profiles"]["1.9.1"]["nominal_20million_matches"]==2219 and r["profiles"]["1.9.1"]["deposited_ffpm_differences"]==0,"Missing archive-wide calculation or actual depth control")
    p=reports["REVIEW-PUBLISHED.json"];versions=[p["versions"][v] for v in ("1.5","1.9.1")]
    require(p["published_2019_table_S3_pairs"]==53 and [v["experimental"]["0"]["exact_directional_recovered"] for v in versions]==[40,42] and p["S4_to_deposited_1p5_exact_row_differences"]=={"table_only":0,"archive_only":0},"Original benchmark did not reproduce")
    require([v["independently_measured_DNA"]["hg19"]["both_oriented_junctions"] for v in versions]==[290,293] and p["Fusions4U"]["programs"]["star-fusion"]["validated"]==2244,"Independent DNA confirmation differs")
    rr=reports["REVIEW-REFERENCES.json"];rt=reports["REVIEW-RETENTION.json"]
    require(len(rr["objects"])==4 and all(x["full_readback"] for x in rr["objects"]) and rt["full_member_readback"] and rt["archived_files"]==620,"Independent benchmark recovery missing")
    o=reports["ORIGINAL-COMPARISON.json"];n=reports["NATIVE-COMPARISON.json"]
    require(o["status"]=="PASS" and n["status"]=="PASS" and o["jar_sha256"]==n["jar_sha256"]==jar and len(o["discovery_profiles"])==10,"Native or upstream scientific validation missing")
    require(len(n["cases"])==9 and sum(v["isoforms"] for v in n["cases"].values())==432 and all(v["native_ffpm_sha256"]==v["original_ffpm_sha256"] for v in n["cases"].values()),"Native EM and FFPM evidence missing")
    for name in ["ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","NATIVE-RETENTION.json"]:
        require(reports[name]["status"]=="PASS","Missing verified "+name)
    require(reports["ORIGINAL-RESTORE.json"]["identical_runtime_records"] and all(x["fully_reread"] for x in reports["ORIGINAL-REFERENCES.json"]["references"]),"Original reference and runtime restoration missing")
    require(reports["ORIGINAL-RETENTION.json"]["members"]==426 and reports["ORIGINAL-RETENTION.json"]["all_members_fully_reread"] and reports["NATIVE-RETENTION.json"]["full_readback"],"Private original and native scientific results lack a complete readback")
    if INSPECTOR:
        checks={x["profile"]:x for x in o["inspection_profiles"]}
        require(o["fusioninspector_release"]=="2.6.0","Bundled inspector version differs")
        for mode in ("inspect","validate"):
            x=checks.get(mode,{})
            require(x.get("status")=="completed" and x.get("candidates")==15 and len(x["tables"])>=2 and all(t["all_scientific_rows_equal"] and t["rows"]>0 for t in x["tables"]),"Missing positive FusionInspector "+mode+" adjudication")
            evidence=x["evidence"]
            expected=[501,61,350] if mode=="inspect" else [512,60,354]
            require(evidence["html_generated"] and evidence["report_json_equal"] and [a["alignment_records"] for a in evidence["alignments"]]==expected and all(a["all_sam_fields_equal"] for a in evidence["alignments"]),"Original evidence alignment or HTML output mismatch: "+mode)
        diag={d["profile"]:d for d in reports["ORIGINAL-DIAGNOSTICS.json"]["profiles"]}
        require(diag["missing-trinity"]["observed"]==3 and diag["igv-reports-1.17.0-incompatible-html"]["observed"]==2 and diag["igv-reports-1.17.0-incompatible-html"]["replacement"]=="igv-reports 1.0.2","Inspector dependency checks missing")
        require(checks.get("validate-empty",{}).get("status")=="no-input-candidates","Missing no-input validation control")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],prior_jar_sha256=base["jar_sha256"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/star_fusion/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"STAR-Fusion corpus re-audit differs")
    record=qualify();status="upstream-adapter-validated";groups=[]
    paper,=[p for p in papers if p["paper_id"]=="P227"]
    source=scan["source_roles"]["P227"]
    loc,=[q for q in source["passages"] if q["index"]==34]
    for fid in FAMILIES:
        item,=[x for x in tools if x["id"]==fid]
        provider,=[x for x in registry if x["id"]==fid]
        require(item["papers"]==PAPERS and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
        event,=[r for r in paper["tools"] if r["tool_id"]==fid]
        review,=[r for r in ledger["reviews"] if r["tool_id"]==fid and r["pmcid"]==paper["pmcid"]]
        require(event["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P227 source locator changed")
        for row in [event,review]:
            row.update(use_summary=METHODS[fid],implementation_scope_note=NOTES[fid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[fid],
                references=source["method_references"],source_locator="P227 ¶34")
        for row in [provider,item]:row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
        entry=ENTRY if fid=="star-fusion" else "src/main/java/org/jlinalg/cli/StarFusionOriginal.java"
        kinds=NATIVE if fid=="star-fusion" else []
        provider.update(current_coverage=status,existing_source=entry,coverage_note=DETAILS[fid])
        item.update(provider,implementation_status=status,implementation_source=entry,implementation_scope=DETAILS[fid],validation_note=ACTION,
                    public_commands=kinds+UPSTREAM,native_commands=kinds,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                    public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                    current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage={"P227":NOTES[fid]},papers=PAPERS,paper_count=len(PAPERS),
                    new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
        if fid=="fusioninspector":
            item["validated_upstream_modes"]=["--inspector validate","--inspector inspect"]
            item["bundled_upstream_version"]="2.6.0"
            item["study_version"]="unreported"
        groups.append((item,{"P227":METHODS[fid]}))
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==175-len(FAMILIES),"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,star_fusion_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key] not in FAMILIES]==[x for x in rows if x[key] not in FAMILIES],"Unrelated record changed: "+path)
    def other(rows):return [dict(p,tools=[r for r in p["tools"] if r["tool_id"] not in FAMILIES]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes={f:NOTES[f] for f in FAMILIES},
                  covered_families=FAMILIES,qualified_family_credit=len(FAMILIES),new_native_family_credit=0,new_upstream_family_credit=len(FAMILIES))
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("STAR-Fusion transcript evidence"+(" and FusionInspector validation" if INSPECTOR else ""),census,DETAIL+" "+OVERVIEW+" "+" ".join(NOTES[k] for k in FAMILIES),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    label="Experimentally validated fusions and DNA evidence"
    for path in META[3:7]:
        marker=f"[Command and comparison results](../../{GUIDE})"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,marker+" · ["+label+"](../star-fusion/REVIEW-PUBLISHED.json)",1).encode()
    for path in META[8:]:
        marker=">Command and study roles</a></aside>"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,'>Command and study roles</a> · <a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/star-fusion/REVIEW-PUBLISHED.json">'+label+'</a></aside>',1).encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
