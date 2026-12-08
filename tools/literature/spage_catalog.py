"""Qualify SpaGE spatial expression transfer, held-out evaluation and the P009 clock-matrix workflow."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(sys.getrecursionlimit(),3000))

import popv_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "cfb541685aff1cf8250771913c34dd1f1354433f"
SCIENCE = "28f170eed63eba61be837f05261ea0ae04ace412"
DIR = "docs/literature/spage/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/spage/README.md", "src/main/java/org/jlinalg/cli/SpageCli.java"
NOTICE = "spage-notice"
NATIVE = ["spage "+op for op in ("predict","leave-one-out","assemble-clock-input","evaluate")]
UPSTREAM = ["spage original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P009"]
METHODS = {"P009":"SpaGE supplied missing clock genes using the training expression reference and 15 principal vectors. The authors floored the entire assembled clock matrix at zero after combining measured and predicted genes. SpaGE also served as a separate predictor alongside Tangram in TISSUE."}
NOTES = {"P009":"P009 used SpaGE to transfer external mouse spatial clock features. Native and original agreed across 4,123,800 T-cell and OPC predictions. The reconstructed old-OPC difference was +4.37 months and the paper reports +4.56 months. Its uncertainty-aware differential analysis used TISSUE with SpaGE and Tangram predictions."}
DETAIL = "SpaGE predicts the expression of unmeasured genes in spatial cells from a normalized single-cell RNA reference. Java supports principal-vector prediction, leave-one-gene-out refits, clock-matrix assembly and per-gene evaluation. The original command runs upstream Python."
OVERVIEW = "The original SpaGE paper reports six mouse benchmark pairings. Three pairings use 3,405 osmFISH cells with different RNA references. All three published osmFISH medians were recovered. Across two full reference comparisons, 8 of 224,730 predictions differed above 1e-7, all within the 14 flagged neighbor ties. Per-gene Spearman agreement measures prediction across spatial cells."
ACTION = "Use consistently normalized matrices and distinct gene and cell identifiers. Hold the target gene out of the shared alignment to measure predictive accuracy. Preserve the original 50-neighbor choice, positive-cosine eligibility and principal-vector settings. Use the historical auto PCA solver and restore the original NumPy RNG state when prior draws changed it. Inspect zero or one eligible neighbor, ties and undefined weights. Preserve raw predictions and floor the entire P009 clock matrix after assembly, including measured features. Reproduce cutoff-tied membership with the matching upstream implementation. Inspect constant or incomplete genes and the reported denominator before interpreting a median. SKIP3 identifies missing prerequisites. FAIL2 identifies invalid inputs or execution failures."
NEXT = "**Next executable priority is TISSUE (P009).** P009 used TISSUE to estimate uncertainty for SpaGE and Tangram predictions in mouse brain. The original method reports eleven benchmarking datasets and provides mouse osmFISH tutorial data for validating conformal prediction intervals and uncertainty-aware downstream analyses. [P009](https://doi.org/10.1038/s41586-024-08334-8) · [Method paper](https://doi.org/10.1038/s41592-024-02184-y) · [Original software and mouse data](https://github.com/sunericd/TISSUE) · [Deposited P009 notebook results](spage/STUDY-TISSUE.json)"

def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java families","native"),("{} missing labels","missing_labels"),("{:,} cataloged paper–tool observations","observations")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("popv/REGISTRY.json","spage/REGISTRY.json")
    headline=["**372 tool families**","128 native Java families","244 upstream integrations","193 missing labels","3,011 cataloged paper–tool observations","[Effective registry](spage/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is SpaGE")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 194 ")]
    eta=old_eta
    for a,b in [("remaining 194 named tools","remaining 193 named tools"),("fixed list of 194 in about 2.9","fixed list of 193 in about 2.9"),("Of the 194 outstanding labels on December 8, 181","Of the 193 outstanding labels on December 8, 180"),("1.9–6.5 weeks","1.9–6.4 weeks")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](spage/README.md)",OVERVIEW+" "+NOTES["P009"]+" [Study validation](spage/PAPERS.md) · [Mouse software comparison](spage/REVIEW.md) · [Full prediction and neighbor-tie results](spage/REVIEW-FULL-PREDICTIONS.json)",
                         ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    files=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in files if p.endswith((".md",".json",".tsv")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "REVIEW-COMPARISON.json","REVIEW-RELEASE.json","REVIEW-FULL-PREDICTIONS.json","REVIEW-PUBLISHED.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json",
              "STUDY-PUBLISHED.json","STUDY-TISSUE.json","STUDY-SENSITIVITY.json","STUDY-PACKAGE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
              "BUILD-FULL-SVD.json","NATIVE-COMPARISON.json","NATIVE-RETENTION.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","ORIGINAL-DIAGNOSTICS.json",
              "ORIGINAL-TUTORIAL.json","ORIGINAL-RUNTIME.json","ORIGINAL-PILOT.json"}
    require(required.issubset(names),"Missing frozen software or public mouse evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Scientific evidence differs: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];code=build["implementation_commit"];jar=build["jar_sha256"]
    require(build["status"]=="PASS" and build["tests_passed"]>=15 and build["jar_bytes"]>0,"Packaged build missing")
    for name in build["source_sha256"]:
        source="src/main/java/org/jlinalg/cli/"+name+".java"
        require(sha(raw_git(code,source).replace(b"\r\n",b"\n"))==build["source_sha256"][name],"Released source differs: "+name)
    for name,digest in build["packaged_resource_sha256"].items():
        require(sha(raw_git(code,"src/main/resources/"+name))==digest,"Released resource differs: "+name)
    native=reports["NATIVE-COMPARISON.json"];original=reports["ORIGINAL-COMPARISON.json"];diag=reports["ORIGINAL-DIAGNOSTICS.json"]
    require(native["status"]=="PASS" and len(native["cases"])==8 and native["predictions_compared_across_cases"]==105030
            and native["max_absolute_difference"]<1.3e-14 and reports["NATIVE-RETENTION.json"]["full_readback"],"Native predictor qualification incomplete")
    require(original["status"]=="PASS" and original["jar_sha256"]==jar and len(original["profiles"])==8
            and original["total_expression_values"]==105030 and diag["jar_sha256"]==jar and len(diag["profiles"])==14
            and diag["profiles"]["advanced-numpy-state"]["checked_values"]==17025 and diag["profiles"]["advanced-numpy-state"]["max_difference"]==0.0
            and len(reports["ORIGINAL-TUTORIAL.json"]["genes"])==5 and reports["ORIGINAL-RETENTION.json"]["all_member_bytes_reread"],"Pinned upstream profiles or diagnostics incomplete")
    for name in ("STUDY-PUBLISHED.json","STUDY-PACKAGE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json"):
        require(reports[name]["status"]=="PASS","Incomplete P009 records: "+name)
    study=reports["STUDY-PACKAGE.json"]
    require(study["jar_sha256"]==jar and set(study["profiles"])=={"T-cell","OPC"} and study["predictions_compared"]==4123800 and study["max_abs_native_prediction_difference"]<2.7e-15
            and study["max_abs_native_age_difference_months"]<7.2e-15 and reports["STUDY-SENSITIVITY.json"]["status"]=="PASS",
            "Public P009 T-cell and OPC transfer comparison incomplete")
    tissue=reports["STUDY-TISSUE.json"]
    require(tissue["status"]=="PASS" and tissue["eligible_gene_denominator"]==206 and tissue["significant_genes_by_comparison"]=={"NSC":52,"T_cell":16},
            "P009 secondary source role and denominators differ")
    roles=reports["SOURCE-ROLES.json"]
    require(roles["status"]=="PASS" and roles["articles"]==250 and list(roles["source_roles"])==PAPERS,"Incomplete fixed corpus audit")
    review=reports["REVIEW-COMPARISON.json"]
    require(review["status"]=="PASS" and review["taxon"]=="Mus musculus" and len(review["profiles"])==12
            and len(reports["REVIEW-PUBLISHED.json"]["benchmark_pairs"])==6,"Incomplete published mouse benchmarks")
    final=reports["REVIEW-RELEASE.json"];full=reports["REVIEW-FULL-PREDICTIONS.json"]
    require(final["status"]=="PASS" and final["jar_sha256"]==jar and final["prior_jar_sha256"]==review["jar_sha256"]
            and final["accuracy_comparisons"]==180 and final["tested_gene_cell_pairs"]==369657 and final["expression_comparisons"]==6450
            and final["identical_scientific_tables"]==48 and final["alignment_tables_with_matching_original_fields"]==6,
            "Corrected independent evaluator and predictor qualification incomplete")
    require(full["status"]=="PASS_WITH_PREDICTION_DIFFERENCES" and full["jar_sha256"]==jar and full["compared_expression_values"]==224730
            and full["expression_differences_over_1e_7"]==8 and sum(p["differences_on_boundary_ties"] for p in full["profiles"].values())==8
            and sum(p["boundary_tied_cell_fits"] for p in full["profiles"].values())==14,"Cutoff tie differences not preserved")
    require(reports["REVIEW-RETENTION.json"]["full_member_readback"] and reports["REVIEW-RETENTION.json"]["archived_files"]==203
            and all(o["full_readback"] for o in reports["REVIEW-REFERENCES.json"]["objects"]),"Independent mouse evidence custody incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/spage/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"Spage corpus re-audit differs")
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="spage"]
    provider,=[x for x in registry if x["id"]=="spage"]
    require(item["papers"]==["P009"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc,=[q for q in source["passages"] if q["index"]==106]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="spage"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="spage" and r["pmcid"]==paper["pmcid"]]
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
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==180,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,spage_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="spage"]==[x for x in rows if x[key]!="spage"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="spage"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("SpaGE spatial expression prediction and held-out accuracy",census,DETAIL+" "+OVERVIEW+" "+NOTES["P009"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"SpaGE",notice))
    label="Full prediction and neighbor-tie results"
    for path in META[3:7]:
        marker=f"[Command and comparison results](../../{GUIDE})"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,marker+" · ["+label+"](../spage/REVIEW-FULL-PREDICTIONS.json)",1).encode()
    for path in META[8:]:
        marker=">Command and study roles</a></aside>"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,'>Command and study roles</a> · <a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/spage/REVIEW-FULL-PREDICTIONS.json">'+label+'</a></aside>',1).encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
