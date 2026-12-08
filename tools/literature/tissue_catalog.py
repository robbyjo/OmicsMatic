"""Qualify TISSUE conformal interval and uncertainty-aware inference for P009 and spatial benchmarking."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(sys.getrecursionlimit(),3000))

import spage_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "f8780886efec1283f83b4a34fc09bc888e8b2527"
SCIENCE = "5a58af01f80acd7bd026b948ca002115280df2c0"
DIR = "docs/literature/tissue/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/tissue/README.md", "src/main/java/org/jlinalg/cli/TissueCli.java"
NOTICE = "tissue-notice"
NATIVE = ["tissue "+op for op in ("graph","predict-spage","intervals","mi-ttest","evaluate","concordant-de")]
UPSTREAM = ["tissue original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P009"]
METHODS = {"P009":"TISSUE calibrated SpaGE and Tangram mouse spatial-expression predictions in ten folds with four gene groups. P009 applied 100 multiple imputations to compare near and far cells, retained directionally concordant differential genes, and reported SpaGE-based statistics for targeted signatures."}
NOTES = {"P009":"P009 used TISSUE to assess uncertainty in imputed spatial expression and test neighborhood effects in the ageing mouse brain."}
DETAIL = "TISSUE estimates uncertainty in spatial gene predictions from held-out measured genes and a spatial neighbor graph. Java supports SpaGE cross-fitting, graph construction, calibration, prediction intervals, multiple-imputation t-tests, held-out coverage and P009 concordance. The original command invokes the selected Python source."
OVERVIEW = "The independent mouse benchmark tested 286,720 held-out intervals for hippocampal seqFISH and primary-cortex STARmap. At 90% nominal coverage the measured fold-weighted coverages were 85.15% and 87.84%. The authors’ Figure 2f provides 21 mouse calibration curves across seven datasets and three predictors. All 40 released numeric P009 concordance decisions matched. Reapplying the cohort criteria selected 26,209 cells versus the notebook’s 26,222."
ACTION = "Use matched cell and gene IDs, held-out calibration predictions and the spatial coordinates or graph that generated the fit. Keep P009 and 1.0.1 release settings explicit. Original coverage excludes zero observed expression, prediction or uncertainty, uses strict interval endpoints and weights folds by the number of held-out genes. Inspect excluded values, pooled group fallbacks and missing intervals. P009’s 15 principal components exceeded the available rank in all ten reconstructed folds. Record any reduced rank and treat the resulting intervals as a sensitivity analysis. SKIP3 identifies missing prerequisites. FAIL2 identifies invalid inputs or execution failures."
NEXT = "**Next executable priority is LCV (P131).** P131 fitted the latent causal variable model to depression and gastrointestinal GWAS summary statistics. Its mixed fourth moments and block jackknife extend the project’s LDSC and harmonization support. The original 52-trait study and independent LDL–coronary disease comparisons provide published checks. The original R and MATLAB repository has no declared redistribution license. Use the equations for native work and a separately supplied upstream installation for comparisons. [P131](https://doi.org/10.1038/s41588-026-02735-3) · [Original method and tables](https://doi.org/10.1038/s41588-018-0255-0) · [Original software](https://github.com/lukejoconnor/LCV) · [Public lipid GWAS](https://csg.sph.umich.edu/willer/public/lipids2013/) · [Public coronary GWAS](https://cardiogramplusc4d.org/data-downloads/)"


def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java families","native"),("{} missing labels","missing_labels"),("{:,} cataloged paper–tool observations","observations")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("spage/REGISTRY.json","tissue/REGISTRY.json")
    headline=["**373 tool families**","129 native Java families","244 upstream integrations","192 missing labels","3,011 cataloged paper–tool observations","[Effective registry](tissue/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is TISSUE")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 193 ")]
    eta=old_eta
    for a,b in [("remaining 193 named tools","remaining 192 named tools"),("fixed list of 193 in about 2.9","fixed list of 192 in about 2.9"),("Of the 193 outstanding labels on December 8, 180","Of the 192 outstanding labels on December 8, 179")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](tissue/README.md)",OVERVIEW+" "+NOTES["P009"]+" [Study validation](tissue/PAPERS.md) · [Mouse software comparison](tissue/REVIEW.md) · [Published mouse calibration curves](tissue/REVIEW-PUBLISHED.json)",
                         ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    files=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in files if p.endswith((".md",".json",".tsv")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "REVIEW-VERSIONS.json","REVIEW-VERSIONS-RETENTION.json","REVIEW-PUBLISHED.json","REVIEW-INITIAL.json","REVIEW-COMPARISON.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json",
              "STUDY-PUBLISHED.json","STUDY-COHORT-CHECK.json","STUDY-INTERVALS.json","STUDY-COHORT.json","STUDY-PACKAGE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","NATIVE-RETENTION.json","NATIVE-COMPARISON.json"}
    require(required.issubset(names),"Missing frozen software or public mouse evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Scientific evidence differs: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];code=build["implementation_commit"];jar=build["jar_sha256"]
    require(build["status"]=="PASS" and build["tests_passed"]>=30 and build["jar_bytes"]>0,"Packaged build missing")
    for name in build["source_sha256"]:
        source="src/main/java/org/jlinalg/cli/"+name+".java"
        require(sha(raw_git(code,source).replace(b"\r\n",b"\n"))==build["source_sha256"][name],"Released source differs: "+name)
    for name,digest in build["packaged_resource_sha256"].items():
        require(sha(raw_git(code,"src/main/resources/"+name))==digest,"Released resource differs: "+name)
    native=reports["NATIVE-COMPARISON.json"]
    require(native["status"]=="PASS" and native["jar_sha256"]==jar and len(native["interval_profiles"])==6 and
            native["interval_profile_values"]==1537100 and native["multiple_imputation_values"]==320 and
            native["crossfit"]["values"]==108960 and native["crossfit"]["nonfinite_status_differences"]==0 and
            all(v["extra_edges"]==0 and v["missing_edges"]==0 for v in native["native_graphs"].values()),
            "Tutorial graph, cross-fitting, interval or multiple-imputation qualification incomplete")
    require(reports["NATIVE-RETENTION.json"]["full_readback"],"Native comparative output archive was not fully restored")
    study=reports["STUDY-PACKAGE.json"]; cohort=reports["STUDY-COHORT.json"]
    require(study["status"]=="PASS" and study["jar_sha256"]==jar and len(study["folds"])==10 and
            len(study["original_exact_settings_failures"])==10 and study["fold_zero_native_crossfit"]["values"]==55002 and
            sum(v["matched"] for v in study["published_concordant_tests"].values())==40 and
            cohort["selected"]==26209 and cohort["published_rows"]==26222,"P009 reconstruction scope differs")
    versions=reports["REVIEW-VERSIONS.json"]
    require(versions["status"]=="PASS" and versions["jar_sha256"]==jar and versions["source_fields_identical"] and
            versions["later_source"]["reference"]["full_readback"] and all(all(v["identical_scientific_tables"].values()) for v in versions["profiles"].values()) and
            reports["REVIEW-VERSIONS-RETENTION.json"]["full_member_readback"],"Two source snapshots or their scientific custody differ")
    roles=reports["SOURCE-ROLES.json"]
    require(roles["status"]=="PASS" and roles["articles"]==250 and list(roles["source_roles"])==PAPERS,"Incomplete fixed corpus audit")
    origin=reports["ORIGINAL-COMPARISON.json"];diagnostics=reports["ORIGINAL-DIAGNOSTICS.json"];ret=reports["ORIGINAL-RETENTION.json"]
    require(origin["status"]=="PASS" and origin["jar_sha256"]==jar and len(origin["profiles"])==6 and diagnostics["jar_sha256"]==jar and
            len(diagnostics["profiles"])==13 and ret["all_member_bytes_reread"] and ret["member_count"]==165,"Incomplete original release qualification")
    require(reports["STUDY-PACKAGE.json"]["status"].startswith("PASS") and reports["STUDY-PUBLISHED.json"]["status"]=="PASS",
            "P009 mouse study qualification incomplete")
    review=reports["REVIEW-COMPARISON.json"];fig=reports["REVIEW-PUBLISHED.json"]
    require(review["status"]=="PASS" and review["species"]=="Mus musculus" and review["jar_sha256"]==jar and len(review["profiles"])==2
            and review["total_intervals"]==286720 and review["total_coverage_fields"]==34104 and review["total_areas"]==698,"Incomplete independent benchmark")
    require(fig["status"]=="PASS" and fig["mouse_datasets"]==7 and fig["plotted_profiles"]==21,"Mouse figure qualification incomplete")
    require(reports["REVIEW-RETENTION.json"]["full_member_readback"] and len(reports["REVIEW-REFERENCES.json"]["objects"])==8 and
            all(o["full_readback"] for o in reports["REVIEW-REFERENCES.json"]["objects"]),"Mouse input or output custody incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/tissue/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"TISSUE corpus re-audit differs")
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="tissue-sc"]
    provider,=[x for x in registry if x["id"]=="tissue-sc"]
    require(item["papers"]==["P009"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc,=[q for q in source["passages"] if q["index"]==106]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="tissue-sc"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="tissue-sc" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P009 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],source_locator="P009 ¶106")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==179,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,tissue_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="tissue-sc"]==[x for x in rows if x[key]!="tissue-sc"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="tissue-sc"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("TISSUE spatial prediction intervals and uncertainty-aware testing",census,DETAIL+" "+OVERVIEW+" "+NOTES["P009"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"TISSUE",notice))
    label="Published mouse calibration curves"
    for path in META[3:7]:
        marker=f"[Command and comparison results](../../{GUIDE})"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,marker+" · ["+label+"](../tissue/REVIEW-PUBLISHED.json)",1).encode()
    for path in META[8:]:
        marker=">Command and study roles</a></aside>"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,'>Command and study roles</a> · <a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/tissue/REVIEW-PUBLISHED.json">'+label+'</a></aside>',1).encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
