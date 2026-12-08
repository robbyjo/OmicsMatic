"""Qualify IsoQuant discovery and quantification on physical RNA standards and endogenous RNA."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(sys.getrecursionlimit(),3000))

import ribowaltz_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "cc91fdb8c624836581f66f5746576b533cf692d2"
SCIENCE = "a20f07142abc89bc43982ccb4f7900e1f36c9838"
DIR = "docs/literature/isoquant/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/isoquant/README.md", "src/main/java/org/jlinalg/cli/IsoquantCli.java"
NOTICE = "isoquant-notice"
NATIVE = ["isoquant model-counts","isoquant tpm"]
UPSTREAM = ["isoquant original"]
COMMANDS = NATIVE + UPSTREAM
PAPERS = ["P027"]
METHODS = {"P027":"P027 used IsoQuant 3.5.0 to identify transcript isoforms from mapped Nanopore reads."}
NOTES = {"P027":"P027 documents the software and its application. Independent comparisons use physical RNA standards, endogenous human RNA and two wild-type C. elegans technical replicates. The paper-specific analytical results remain outside this qualification."}
DETAIL = "IsoQuant discovers and quantifies transcript isoforms from long RNA reads. The upstream adapter runs IsoQuant 3.5.0. Native Java computes source-compatible model counts and TPM."
OVERVIEW = "On physical R10.4 spike-ins, IsoQuant recovered 52 of 69 expressed transcripts, including 10 of 26 withheld from the annotation. Four source replays matched 44 original products. Native counts and 748 TPM entries agreed. The independent Isosceles benchmark yielded 39 of 59 true intron chains and four false positives."
ACTION = "Use the corrected Zenodo 7611877 BAM labels, keep source mapping order and use --check-counts for independent verification. Record the count strategy and TPM denominator. Inspect the caller log for low poly(A) evidence or annotation conflicts. SKIP3 identifies missing inputs or runtime and FAIL2 identifies invalid inputs or an unsuccessful run."
NEXT = "**Next executable priority is STAR-Fusion (P227).** P227 used version 1.10.1 to screen whole-blood RNA for fusion transcripts and used FusionInspector for supporting evidence. The BSD-3-Clause caller builds on STAR. Its benchmark covers 60 human cell lines using cross-method consensus, and Fusions4U provides matched RNA and DNA evidence for 328 cell lines. [P227](https://doi.org/10.1016/j.ajhg.2024.06.017) · [STAR-Fusion](https://github.com/STAR-Fusion/STAR-Fusion) · [60-line benchmark](https://doi.org/10.1186/s13059-019-1842-9) · [Fusions4U](https://pmc.ncbi.nlm.nih.gov/articles/PMC12752044/)"


def totals():
    old=prior.totals()
    return dict(old,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("ribowaltz/REGISTRY.json","isoquant/REGISTRY.json")
    headline=["**377 tool families**","132 native Java families","245 upstream integrations","188 missing labels","3,011 cataloged paper–tool observations","[Effective registry](isoquant/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is IsoQuant")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 189 ")]
    eta=old_eta
    for a,b in [("remaining 189 named tools","remaining 188 named tools"),("fixed list of 189 in about 2.9","fixed list of 188 in about 2.8"),("Of the 189 outstanding labels on December 8, 176","Of the 188 outstanding labels on December 8, 175")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](isoquant/README.md)",OVERVIEW+" "+NOTES["P027"]+" [Study roles](isoquant/PAPERS.md) · [Independent benchmark](isoquant/REVIEW.md) · [Physical RNA reference comparisons](isoquant/REVIEW-PUBLISHED.json)",ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    files=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in files if p.endswith((".md",".json",".tsv")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json",
              "REVIEW-EXTERNAL.json","STUDY-PUBLICATION.json","STUDY-HOST.json","STUDY-SCIENCE.json","STUDY-INPUTS.json","STUDY-FRACTIONAL.json","STUDY-PACKAGE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","NATIVE-RETENTION.json","NATIVE-COMPARISON.json"}
    require(required.issubset(names),"Missing frozen software or isoform evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Scientific evidence differs: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];code=build["implementation_commit"];jar=build["jar_sha256"]
    require(build["status"]=="PASS" and build["tests_passed"]>=10 and build["jar_bytes"]>0,"Packaged build missing")
    for name in build["source_sha256"]:
        source="src/main/java/"+name+".java"
        require(sha(raw_git(code,source).replace(b"\r\n",b"\n"))==build["source_sha256"][name],"Released source differs: "+name)
    for name,digest in build.get("packaged_resource_sha256",{}).items():
        require(sha(raw_git(code,"src/main/resources/"+name))==digest,"Released resource differs: "+name)

    n=reports["NATIVE-COMPARISON.json"];o=reports["ORIGINAL-COMPARISON.json"];diag=reports["ORIGINAL-DIAGNOSTICS.json"]
    require(all(x["jar_sha256"]==jar and x["status"]=="PASS" for x in [n,o,diag]),"Final native/original package mismatch")
    require(n["tpm_feature_rows"]==17723 and len(n["results"])==9,"Native human quantification incomplete")
    require(len(o["profiles"])==4 and o["product_count"]==36 and len(diag["checks"])>5,"Original comparisons or diagnostic controls incomplete")
    require(reports["ORIGINAL-RETENTION.json"]["fully_reread"] and reports["NATIVE-RETENTION.json"]["full_readback"],"Original and native custody unverified")
    roles=reports["SOURCE-ROLES.json"]
    require(roles["articles"]==250 and set(roles["source_roles"])=={"P027"} and roles["source_roles"]["P027"]["role"]=="applied" and
            roles["source_roles"]["P027"]["method_references"]==["CR53"],"Corpus role mismatch")
    for name in required:
        if name.startswith("STUDY-") and name.endswith(".json"):
            require(reports[name]["status"].startswith("PASS"),"Missing source or independent host qualification: "+name)
    study=reports["STUDY-PACKAGE.json"];fractions=reports["STUDY-FRACTIONAL.json"]
    require(study["status"]=="PASS_EXTERNAL_HOST_CONTROL" and study["jar_sha256"]==fractions["jar_sha256"]==jar
            and set(study["runs"])=={"ERR3245472","ERR3245473"} and all(v["all_eleven_products_equal"] and v["all_native_tpm_values_equal_at_source_precision"] for v in study["runs"].values()) and
            all(v["full_original_and_native_count_and_tpm_equality"] for v in fractions["runs"]),"External technical-library results differ")
    require(reports["STUDY-PUBLICATION.json"]["geo"]["GSE288884"]["sample_records"]==30 and reports["STUDY-PRIVATE-RETENTION.json"]["full_member_sha256_readback"],"Study documentation or custody incomplete")
    rev=reports["REVIEW-COMPARISON.json"];f=reports["REVIEW-PUBLISHED.json"];e=reports["REVIEW-EXTERNAL.json"]
    require(rev["status"]=="PASS" and rev["jar_sha256"]==jar and len(rev["profiles"])==4 and rev["total_model_count_rows"]==240 and
            rev["total_normalized_abundances"]==748 and rev["total_original_product_checks"]==44,"Physical RNA package comparison incomplete")
    require(f["profiles"]["R10-reduced"]["novel"]["true_positive"]==10 and f["profiles"]["R9-reduced"]["novel"]["true_positive"]==8 and len(f["printed_table5_fields"])==12 and len(f["published_fig2a_fields"])==15 and f["withheld_gtf_and_methods"]==26 and f["caption_last_sentence"]==23,"Published figure or caption reconciliation incomplete")
    require(e["total_published_comparisons"]==29 and e["observed_metrics"]["GM12878"]["illumina_TPM_strictly_above_one"]==20531,"Independent external SIRV, sequin and endogenous data incomplete")
    require(reports["REVIEW-RETENTION.json"]["full_member_readback"] and reports["REVIEW-RETENTION.json"]["archived_files"]==203 and
            len(reports["REVIEW-REFERENCES.json"]["objects"])==9 and all(x["full_readback"] for x in reports["REVIEW-REFERENCES.json"]["objects"]),"Independent custody unverified")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/isoquant/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"IsoQuant corpus re-audit differs")
    record=qualify()
    status="upstream-adapter-validated"
    item,=[x for x in tools if x["id"]=="isoquant"]
    provider,=[x for x in registry if x["id"]=="isoquant"]
    require(item["papers"]==["P027"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc,=[q for q in source["passages"] if q["index"]==26]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="isoquant"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="isoquant" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P027 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],source_locator="P027 ¶26")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==175,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,isoquant_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="isoquant"]==[x for x in rows if x[key]!="isoquant"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="isoquant"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("IsoQuant transcript discovery and quantification",census,DETAIL+" "+OVERVIEW+" "+NOTES["P027"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"IsoQuant",notice))
    label="Physical RNA reference comparisons"
    for path in META[3:7]:
        marker=f"[Command and comparison results](../../{GUIDE})"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,marker+" · ["+label+"](../isoquant/REVIEW-PUBLISHED.json)",1).encode()
    for path in META[8:]:
        marker=">Command and study roles</a></aside>"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,'>Command and study roles</a> · <a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/isoquant/REVIEW-PUBLISHED.json">'+label+'</a></aside>',1).encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
