"""Publish validated sccomp operations and include the newly verified P145 figure legend use."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

# Frozen transitions import their predecessors to verify catalog continuity.
sys.setrecursionlimit(max(sys.getrecursionlimit(), 3000))
import numbat_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "f8d4144cf081fa16373bdf962ace82a0196cabfe"
SCIENCE = "dd108938fa898dfe62784a8243cba1ebfba8725a"
DIR = "docs/literature/sccomp/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/sccomp/README.md", "src/main/java/org/jlinalg/cli/SccompCli.java"
NOTICE = "sccomp-notice"
NATIVE = ["sccomp "+op for op in ("prepare","posterior-test","likelihood","predict")]
UPSTREAM = ["sccomp original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P145","P228"]
METHODS = {"P145":"Used sccomp to compare cell-type proportions between genotypes in human neuronal cultures, adjusting for experiment date.","P228":"Used sccomp to compare cell-type proportions in day-75 cortical organoids from three control and three Smith–Magenis syndrome lines."}
NOTES = {"P145":"P145 names the sccomp test in its Figure 6 legend for two contrasts in 14 neuronal culture replicates.","P228":"P228 identified cycling radial glia as the only cell group increased at a reported FDR below 0.05."}
DETAIL = "sccomp fits Bayesian models for cell-type composition and variability. The original sccomp 2.0.0 Stan workflow fits real sample counts. Native Java prepares sample-level tables, evaluates posterior effects and contrasts, calculates pointwise likelihoods and predicts fitted proportions from exported draws."
OVERVIEW = "Two original sccomp input profiles were tested on 1,697 spleen cells from six Tabula Muris mice across three cell groups. The qualification covers count data with outlier handling and continuous proportions. P145 and P228 report sccomp use in human samples."
ACTION = "Preserve donor, replicate, time and batch identities and supply explicit zero counts for measured absent groups. Check the model formula, priors, convergence and outlier status. Use normalized variability draws for variability inference. Distinguish Bayesian FDR from a frequentist adjusted P value. Supply the source model matrix and align parameters and cell groups by name. Original 2.0.0 prediction can cap draws at the per-chain iteration count. Match the original draw subset when comparing its summaries. Preserve blank original chain labels when draw IDs are globally unique. Mixed labels or duplicated coefficient keys require an explicit draw mapping. SKIP3 identifies unavailable inputs or runtime. FAIL2 identifies invalid inputs or an analysis failure."

NEXT = ("**Next executable priority is popV 0.2.2 (P093).** P093 evaluated cell-type label transfer from the human Tabula Sapiens reference to the Lung Cell Atlas query. The paper pins 0.2.2, the original software is MIT-licensed, and the authors deposited the corrected reference and provided a minimal tutorial dataset. Compare consensus votes and ontology accuracy with manual annotations and validate the underlying classifiers separately. [P093](https://doi.org/10.1038/s41588-024-01993-3) · [Source and tutorial](https://github.com/YosefLab/popV) · [Corrected reference](https://doi.org/10.5281/zenodo.7587774)")

def totals():
    old=prior.totals()
    return dict(old,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1,
                observations=old["observations"]+1,reviewed_uses=old["reviewed_uses"]+1)


def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels"),("{:,} cataloged paper–tool observations","observations")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("numbat/REGISTRY.json","sccomp/REGISTRY.json")
    headline=["**370 tool families**","127 native Java families","243 upstream integrations","195 missing labels","3,011 cataloged paper–tool observations","[Effective registry](sccomp/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is sccomp")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 196 ")]
    eta=old_eta
    for a,b in [("remaining 196 named tools","remaining 195 named tools"),("fixed list of 196","fixed list of 195"),("Of the 196 outstanding labels on December 8, 183","Of the 195 outstanding labels on December 8, 182")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](sccomp/README.md)",OVERVIEW+" "+NOTES["P228"]+" "+NOTES["P145"]+" [Study validation](sccomp/PAPERS.md) · [Mouse software comparison](sccomp/ORIGINAL-MOUSE.json)",
                         ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    # Public admission uses the open mouse experiment, original software and paper role locators.
    # Optional human validations remain independently custodied.
    names=["PAPERS.md","BUILD.json","SOURCE-ROLES.json","ORIGINAL-MOUSE.json"]
    hashes,reports={},{}
    for name in names:
        data=raw_git(SCIENCE,DIR+name)
        require(data.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Current scientific record differs from freeze: "+name)
        hashes[name]=sha(data)
        if name.endswith(".json"):reports[name]=json.loads(data)
    build=reports["BUILD.json"];jar=build["jar_sha256"];code=build["implementation_commit"]
    require(build["status"]=="PASS" and build["tests_passed"]>=16 and build["jar_bytes"]>0,"Packaged scientific build incomplete")
    for stem,wanted in build["source_sha256"].items():
        path="src/main/java/org/jlinalg/cli/"+stem+".java"
        blob=raw_git(code,path)
        require(sha(blob)==wanted and (ROOT/path).read_bytes().replace(b"\r\n",b"\n")==blob.replace(b"\r\n",b"\n"),"Changed implemented source: "+path)
    scan=reports["SOURCE-ROLES.json"];roles=scan["source_roles"]
    require(scan["status"]=="PASS" and scan["articles"]==250 and sorted(roles)==PAPERS and roles["P145"]["method_references"]==["CR50"]
            and [(p["locator"],p["text_sha256"]) for p in roles["P145"]["scoped_passages"] if p["locator"]=="Fig6/caption"]==
                [("Fig6/caption","a3b853c557c35989072f083a1fec42961edae82caccf059d195ec27a88bc1834")]
            and [(p["index"],p["sha256"]) for p in roles["P228"]["passages"]]==
                [(11,"9e7193eb474ac7e80e9dc1405924648b0235a0ed40749df1113df4fde07b735c")],"Source-role qualification changed")
    mouse=reports["ORIGINAL-MOUSE.json"]
    require(mouse["status"]=="PASS" and mouse["jar_sha256"]==jar and mouse["taxon"]=="Mus musculus"
            and mouse["samples"]==6 and mouse["cells"]==1697 and mouse["groups"]==3
            and len(mouse["profiles"])==2 and mouse["reference"]["fully_reread"],
            "Original and native measured mouse qualification missing")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/sccomp/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"sccomp corpus re-audit differs")
    record=qualify()
    status="upstream-adapter-validated"
    item,=[x for x in tools if x["id"]=="sccomp"]
    provider,=[x for x in registry if x["id"]=="sccomp"]
    require(item["papers"]==["P228"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid]
        if pid=="P228":
            loc=source["passages"][0]
            entry,=[r for r in paper["tools"] if r["tool_id"]=="sccomp"]
            review,=[r for r in ledger["reviews"] if r["tool_id"]=="sccomp" and r["pmcid"]==paper["pmcid"]]
            require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P228 source locator changed")
        else:
            require(not any(r["tool_id"]=="sccomp" for r in paper["tools"]),"P145 already present")
            loc,=[v for v in source["scoped_passages"] if v["locator"]=="Fig6/caption"]
            common=dict(tool_id="sccomp",analysis_role="Differential composition in neuronal cultures with experiment-date adjustment",matched_text="sccomp test",
                    evidence_anchor_kind="jats-figure-caption",evidence_caption_sha256=loc["text_sha256"],evidence_caption_locator=loc["locator"],evidence_section="Figure 6 caption",
                    evidence_locator=paper["fulltext_url"]+"#Fig6")
            entry=dict(common,tool="sccomp",extraction_score=15,usage_context="analysis-figure-legend",review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                       version_reported_near_name=None,evidence_selection="individually-reviewed-figure-caption")
            review=dict(common,pmcid=paper["pmcid"],doi=paper["doi"],version_reported=None)
            paper["tools"].append(entry);ledger["reviews"].append(review)
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],references=source["method_references"],
                reported_version=None,comparison_version="2.0.0")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==182,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,sccomp_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="sccomp"]==[x for x in rows if x[key]!="sccomp"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="sccomp"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=1,newly_reviewed_paper_uses=["P145"],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("sccomp cell-type composition and variability",census,DETAIL+" "+OVERVIEW+" "+NOTES["P145"]+" "+NOTES["P228"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"sccomp",notice))
    view=META[8]
    html=after[view].decode()
    caption="if(t.evidence_anchor_kind==='jats-figure-caption'){return '<strong>Main article JATS figure caption</strong><br><a data-link=\"'+esc(t.evidence_locator)+'\">'+esc(t.evidence_section)+'</a><br><code>'+esc(t.evidence_caption_sha256)+'</code>';}"
    fn="function primaryEvidence(t){"
    require(html.count(fn)==1,"Missing primary evidence renderer")
    after[view]=html.replace(fn,fn+caption).encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
