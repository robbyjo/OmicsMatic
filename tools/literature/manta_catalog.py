"""Qualify the historical Manta workflow and native review of P089 human structural variants."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import delly_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "21062c40e6df5cc3b69d8d67322cc436b9a95d1a"
SCIENCE = "55afee07b5413cf1ec9047e587422c7ffe45483c"
DIR = "docs/literature/manta/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/manta/README.md", "src/main/java/org/jlinalg/cli/MantaCli.java"
NOTICE = "manta-notice"
NATIVE = ["manta review-loci","manta review-bedpe","manta read-frequency"]
UPSTREAM = ["manta original-call"]
COMMANDS = UPSTREAM+NATIVE
PAPERS = ["P089"]
METHODS = {"P089":"Identified somatic BCL2 and MYC rearrangements with Manta 1.4.0 in longitudinal lymphoma genomes. The authors applied default filters, inspected candidate junctions in IGV 2.7.2 and estimated their frequencies from junction and reference reads."}
NOTES = {"P089":"The figure used eight paired cases. The released BEDPE contains 18 rows across nine case labels. Controlled patient alignments and the original visual review decisions remain unavailable for an independent caller replay."}
DETAIL = ("Manta detects structural variants from paired-end alignments. The original 1.4.0 workflow runs somatic and germline calling. Three native Java commands review VCF junctions, intersect published BEDPE endpoints and calculate frequencies from explicit junction and reference read counts.")
OVERVIEW = ("In P089, native Java reproduced all 55 released frequency rows, the 38 figure-workbook observations and five comparisons of the published BEDPE. In an independent SEQC2 tumor–normal pair, eleven technical replicates contained 13,135 adjacencies. "
            "BCFtools and BEDTools comparisons verified 210,160 submitted decisions, including 1,129 distinct breakend pairs resolved using mate confidence intervals.")
ACTION = ("Use the pinned 1.4.0 release and a private Python 2.7 interpreter for original calling. The upstream Manta repository was archived in 2025. Match the indexed reference, alignments and target BED to the same assembly. Supply verified VCF sample labels or an explicit eight-column site-only copy. "
          "Use both records of a reciprocal MATEID pair and inspect UNRESOLVED junctions in evidence.tsv. Point, confidence and span overlap answer different questions. Review selected alignments in IGV. For the paper’s frequency calculation, supply the reported junction and two reference counts. "
          "SKIP3 identifies a missing prerequisite. FAIL2 identifies invalid input or an unsuccessful analysis. Inspect WARNINGS.md for the affected path and recovery action.")
NEXT = ("**Next executable priority is ExpansionHunter (P179).** The ataxia paper used version 5.0.0 for targeted short-read repeat genotyping, including ZFHX3. Its tagged Apache 2.0 release, locus catalog and human benchmark inputs support a direct comparison. The separately named ExpansionHunter Denovo remains a distinct discovery tool. "
        "Bionano Solve and Bionano Access each occur in P082 and P225. Their historical runtimes and applicable terms still need verification. Image Studio/Lite occurs in six papers and its current edition requires registration. "
        "[P179](https://doi.org/10.1016/j.ajhg.2023.11.008) · [ExpansionHunter 5.0.0](https://github.com/Illumina/ExpansionHunter/releases/tag/v5.0.0) · [Tagged license](https://github.com/Illumina/ExpansionHunter/blob/v5.0.0/LICENSE.txt)")

def totals():
    old=prior.totals()
    return dict(old,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]); require(intro.count(was)==1,"Unrecognized previous handover census")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("delly/REGISTRY.json","manta/REGISTRY.json")
    headline=["**364 tool families**","126 native Java families","238 upstream integrations","201 missing labels","3,010 cataloged paper–tool observations","[Effective registry](manta/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Handover census and effective registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is Manta")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 202 ")]
    eta=old_eta
    for a,b in [("remaining 202 named tools","remaining 201 named tools"),("fixed list of 202 in about 3.1","fixed list of 201 in about 3.0"),
                ("Of the 202 outstanding labels on December 8, 189","Of the 201 outstanding labels on December 8, 188")]:
        require(eta.count(a)==1,"Unexpected dated ETA marker: "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](manta/README.md)",OVERVIEW+" "+NOTES["P089"]+" [Study](manta/PAPERS.md) · [Independent comparison](manta/REVIEW.md)",
                         ACTION,NEXT,*queue,eta,*history]).encode()

def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","NATIVE.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "NATIVE-DEMO.json","NATIVE-JOINT.json","NATIVE-RETENTION.json","ORIGINAL-COMPARISON.json",
              "ORIGINAL-DIAGNOSTICS.json","ORIGINAL-REGIONAL.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","STUDY-PRIVATE-RETENTION.json",
              "STUDY-PUBLISHED.json","STUDY-NATIVE.json","STUDY-REFERENCES.json","STUDY-SOURCES.json",
              "REVIEW-SOURCES.json","REVIEW-INDEPENDENT.json","REVIEW-PACKAGE.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json"}
    require(required.issubset(names),"Missing scientific evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Current scientific record differs from freeze: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];jar=build["jar_sha256"];code=build["implementation_commit"]
    require(build["status"]=="PASS" and build["tests_passed"]>=12 and build["jar_bytes"]>0,"Packaged scientific build missing")
    for stem,wanted in build["source_sha256"].items():
        f="src/main/java/org/jlinalg/cli/"+stem+".java"
        require(sha(raw_git(code,f))==wanted and (ROOT/f).read_bytes().replace(b"\r\n",b"\n")==raw_git(code,f).replace(b"\r\n",b"\n"),"Changed implemented source: "+f)
    roles=reports["SOURCE-ROLES.json"]
    require(roles["status"]=="PASS" and roles["articles"]==250 and list(roles["source_roles"])==PAPERS
            and [r["index"] for r in roles["source_roles"]["P089"]["passages"]]==[33] and roles["source_roles"]["P089"]["method_references"]==["CR72"],
            "P089 source evidence changed")
    for f,n in [("NATIVE-DEMO.json",10),("NATIVE-JOINT.json",12)]:
        require(reports[f]["status"]=="PASS" and reports[f]["profiles_validated"]==n and reports[f]["jar_sha256"]==jar,"Native review evidence missing: "+f)
    study=reports["STUDY-NATIVE.json"];published=reports["STUDY-PUBLISHED.json"]
    require(study["status"]=="PASS" and study["jar_sha256"]==jar and study["frequency"]["authors"]["rows"]==55
            and study["frequency"]["workbook"]["rows"]==38 and len(study["coordinate_review"])==5
            and all(r["all_fields_checked"] and r["submitted"]==18 for r in study["coordinate_review"].values())
            and published["source_figure_used_eight_paired_case_labels"] and published["supplement_table_2_distinct_case_labels"]==9,
            "Study result or patient denominator changed")
    package=reports["REVIEW-PACKAGE.json"]; independent=reports["REVIEW-INDEPENDENT.json"]
    require(package["jar_sha256"]==jar and package["profiles"]==176 and package["input_guard_fail2"]==11
            and package["totals"]==dict(evidence_rows=210160,target_matches=351601,candidate_vcf_records=146862)
            and package["partial_candidate_outputs"]==0 and independent["adjacencies"]==13135 and independent["pairing"]["reciprocal_confidence"]==1129
            and independent["truth_events"]==1788 and reports["REVIEW-SOURCES.json"]["biological_pairs"]==1
            and reports["REVIEW-SOURCES.json"]["total_records"]==16325 and reports["REVIEW-RETENTION.json"]["complete_readback"]
            and all(r["complete_readback"] for r in reports["REVIEW-REFERENCES.json"]["reference_objects"]),
            "Independent readback or interval decisions incomplete")
    orig=reports["ORIGINAL-COMPARISON.json"];diag=reports["ORIGINAL-DIAGNOSTICS.json"]
    require(orig["status"]==diag["status"]=="PASS" and orig["jar_sha256"]==diag["jar_sha256"]==jar and orig["profiles"]==5
            and len(orig["callsets"])==17 and len(diag["profiles"])==7 and diag["remaining_owned_analysis_processes"]==0,
            "Original source workflow, comparison or actionable diagnostics incomplete")
    require(len(reports["ORIGINAL-REFERENCES.json"]["references"])==3 and reports["ORIGINAL-RETENTION.json"]["all_members_fully_reread"],
            "Original runtime and reference custody incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/manta/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"Manta corpus re-audit differs")
    record=qualify()
    status="upstream-adapter-validated"
    item,=[x for x in tools if x["id"]=="manta"]
    provider,=[x for x in registry if x["id"]=="manta"]
    require(item["papers"]==["P089"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc=source["passages"][0]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="manta"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="manta" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P089 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],reported_version="1.4.0",comparison_version="1.4.0")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==188,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,manta_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="manta"]==[x for x in rows if x[key]!="manta"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="manta"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("Manta structural-variant calling and junction review",census,DETAIL+" "+OVERVIEW+" "+NOTES["P089"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"Manta",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
