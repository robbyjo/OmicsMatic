"""Qualify the ExpansionHunter Denovo genome-wide discovery and P179 candidate review."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import expansionhunter_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "d7ec1d6602b6c214b537b8d71b18488be3cb8693"
SCIENCE = "e4e2151dfde47c25be478d8aad99d471b7c8ad90"
DIR = "docs/literature/expansionhunter-denovo/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/expansionhunter-denovo/README.md", "src/main/java/org/jlinalg/cli/ExpansionHunterDenovoCli.java"
NOTICE = "expansionhunter-denovo-notice"
NATIVE = ["expansionhunter-denovo "+op for op in ("case-control-locus","case-control-motif","outlier-locus","outlier-motif","intersect-ibd","match-loci")]
UPSTREAM = ["expansionhunter-denovo original-profile","expansionhunter-denovo original-merge"]
COMMANDS = UPSTREAM+NATIVE
PAPERS = ["P179"]
METHODS = {"P179":"Used ExpansionHunter Denovo 0.9.0 for genome-wide discovery of repeat expansions in an ataxia pedigree. The authors intersected candidates with shared identity-by-descent intervals, identified the ZFHX3 CCG-motif region and then reviewed the supporting reads."}
NOTES = {"P179":"The released ZFHX3 candidate has raw P=0.07864 and Bonferroni P=1. The discovery inference used shared inheritance and manual review. The individual Swedish sequencing datasets require controlled access; the published summary does not identify the exact number of corrected tests."}
DETAIL = ("ExpansionHunter Denovo discovers repeat expansions from short-read alignments. Its original 0.9.0 profiler and merger generate cohort profiles. Six native Java commands compare case and control locus or motif counts, score outliers, intersect approximate candidates with shared identity-by-descent intervals and match calls to assembly truth.")
OVERVIEW = ("The P179 candidate overlaps all five released interval rows, which represent four distinct intervals. Two were available before the discovery. In the independent SynDip benchmark, the 30× profile detected 321 of 361 pure expansions of at least 150 bp. Among 45,071 eligible call intervals, 44,158 had no matching high-confidence assembly expansion. Five WGS depths and an exome assay represent one synthetic diploid genome.")
ACTION = ("Use the study's 0.9.0 release and a reference matching the alignments. BAM profiling streams records without an alignment index. Supply a FASTA index for CRAM and cohort merging. Verify sample identifiers, case/control labels and depth in the cohort manifest. Counts absent for a sample contribute zero. The original profile reports 30×-normalized counts while the cohort test normalizes to 40×. Review WARNINGS.md for sparse or missing controls and excluded intervals. "
          "The source permutation test samples pooled ranks with replacement. Genome positions inferred from anchored reads are approximate. For the SynDip comparison use the same assembly, confidence regions, normalized motif and 600 bp window. Check raw and adjusted P values separately and seek orthogonal confirmation of candidate expansions. SKIP3 identifies a missing prerequisite and FAIL2 identifies invalid input or failed execution.")
NEXT = ("**Next executable priority is RE2C (P123).** The authors used the Lin–Sullivan fixed-effect method to combine summary statistics from overlapping GWAS. The public GPL-3.0 implementation has worked estimates, standard errors and a correlation matrix suitable for a direct numerical comparison. "
        "Bionano Solve and Bionano Access each occur in P082 and P225. Their historical runtimes and applicable terms still need verification. Image Studio/Lite occurs in six papers and its current edition requires registration. "
        "[P123](https://doi.org/10.1038/s41588-026-02741-5) · [RE2C source and example](https://github.com/cuelee/RE2C)")

def totals():
    old=prior.totals()
    return dict(old,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]); require(intro.count(was)==1,"Unrecognized previous handover census")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("expansionhunter/REGISTRY.json","expansionhunter-denovo/REGISTRY.json")
    headline=["**366 tool families**","126 native Java families","240 upstream integrations","199 missing labels","3,010 cataloged paper–tool observations","[Effective registry](expansionhunter-denovo/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Handover census and effective registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is ExpansionHunter Denovo")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 200 ")]
    eta=old_eta
    for a,b in [("remaining 200 named tools","remaining 199 named tools"),("fixed list of 200 in about 3.0","fixed list of 199 in about 3.0"),
                ("1.9–6.7 weeks","1.9–6.6 weeks"),("Of the 200 outstanding labels on December 8, 187","Of the 199 outstanding labels on December 8, 186")]:
        require(eta.count(a)==1,"Unexpected dated ETA marker: "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](expansionhunter-denovo/README.md) · [Case-control, outlier and interval methods](expansionhunter-denovo/NATIVE.md)",OVERVIEW+" "+NOTES["P179"]+" [Study](expansionhunter-denovo/PAPERS.md) · [Independent comparison](expansionhunter-denovo/REVIEW.md)",
                         ACTION,NEXT,*queue,eta,*history]).encode()

def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","NATIVE.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "NATIVE-COMPARISON.json","NATIVE-RETENTION.json","STUDY-NATIVE.json","STUDY-PUBLISHED.json","STUDY-CONTROL.json","STUDY-ASSEMBLY.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
              "ORIGINAL-COUNTS.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json",
              "REVIEW-SOURCES.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json","REVIEW-DIRECT.json","REVIEW-BENCHMARK.json","REVIEW-PACKAGE.json"}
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
    roles=reports["SOURCE-ROLES.json"];role=roles["source_roles"]["P179"]
    require(roles["status"]=="PASS" and roles["articles"]==250 and list(roles["source_roles"])==PAPERS and
            [p["index"] for p in role["passages"]]==[6] and role["method_references"]==["bib17"],"P179 source role changed")
    source=reports["REVIEW-SOURCES.json"];bench=reports["REVIEW-BENCHMARK.json"];direct=reports["REVIEW-DIRECT.json"]
    measured=reports["REVIEW-PACKAGE.json"];profile=bench["profiles"]["30x"];counts=profile["calls"]
    require(source["source_object_count"]==28 and source["source_object_bytes"]==119613568 and len(bench["profiles"])==6 and
            sum(p["input_calls"] for p in bench["profiles"].values())==191833 and
            sum(p.get("published_truth_decisions_equal",0) for p in bench["profiles"].values())==388235 and
            profile["strata"]["pure_ge150"]=={"truth":361,"matched":321} and counts["UNMATCHED"]==44158 and counts["MATCHED"]==913 and
            bench["zero_length_truth"]==322 and direct["reference_scan"]=={"reference_intervals":4826547,"unmatched_calls":165822,"with_reference":22972} and
            sum(p["truth_rows"] for p in direct["profiles"].values())==465882 and sum(p["call_rows"] for p in direct["profiles"].values())==169630,
            "Released study measurements or independent replay of the Broad comparator incomplete")
    require(len(measured["profiles"])==10 and measured["jar_sha256"]==jar and
            measured["totals"]=={"calls":448233,"truth":776470,"matched_pairs":7799} and
            reports["REVIEW-RETENTION.json"]["all_members_fully_reread"] and
            len(reports["REVIEW-REFERENCES.json"]["references"])==2 and all(r["complete_readback"] for r in reports["REVIEW-REFERENCES.json"]["references"]),
            "Independent native comparison or reference readback incomplete")
    study=reports["STUDY-NATIVE.json"]; published=reports["STUDY-PUBLISHED.json"]; control=reports["STUDY-CONTROL.json"]
    require(study["jar_sha256"]==jar and study["original_merges"]==4 and
            sum(p["individuals"] for p in study["source_profile_comparisons"])==260 and
            sum(p["identical_original_outputs"] for p in study["source_profile_comparisons"])==780 and
            sum(p["native_null_source_skip3"] for p in study["cohort_comparisons"])==6 and
            [p["matched"] for p in study["source_duplicate_intersections"]]==[5,5] and
            published["shared_segments"]==5 and published["unique_segment_coordinates"]==4 and
            published["discovery_stage_rows"]==2 and published["postdiscovery_rows"]==3 and
            float(published["raw_p"])==0.07864 and float(published["bonferroni_p"])==1 and
            not published["exact_test_denominator_available"] and
            (control["external_assembly_donors"],control["high_assembly_group"],control["short_assembly_group"])==(39,4,35),
            "Published P179 case evidence or independent population comparison changed")
    require(len(reports["STUDY-REFERENCES.json"]["objects"])==7 and all(v["complete_generation_readback"] for v in reports["STUDY-REFERENCES.json"]["objects"]),
            "Study reference recovery incomplete")
    cohort=reports["NATIVE-COMPARISON.json"]
    require(cohort["jar_sha256"]==jar and cohort["cohort_comparisons"]==38 and cohort["matched_output_rows"]==558 and
            reports["NATIVE-RETENTION.json"]["all_members_fully_reread"] and reports["NATIVE-RETENTION.json"]["scientific_files"]==102,
            "Native cohort method or recovery comparison incomplete")
    original=reports["ORIGINAL-COMPARISON.json"];diag=reports["ORIGINAL-DIAGNOSTICS.json"];counts=reports["ORIGINAL-COUNTS.json"]
    require(original["jar_sha256"]==diag["jar_sha256"]==jar and (original["profiles"],original["merges"],original["identical_profile_files"])==(42,6,139) and
            diag["count"]==20 and len(diag["controls"])==20 and counts["primary_records"]==30136798 and counts["people"]==6 and
            reports["ORIGINAL-RUNTIME.json"]["version"]=="0.9.0" and len(reports["ORIGINAL-REFERENCES.json"]["references"])==3 and
            reports["STUDY-PRIVATE-RETENTION.json"]["files"]==3321 and reports["STUDY-PRIVATE-RETENTION.json"]["all_members_verified_by_complete_readback"],
            "Original runtime or retained clinical evidence incomplete")
    require(all(reports[n].get("status")=="PASS" for n in required if n.endswith(".json") and "status" in reports[n]),"Scientific evidence is incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/expansionhunter-denovo/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"ExpansionHunter corpus re-audit differs")
    record=qualify()
    status="upstream-adapter-validated"
    item,=[x for x in tools if x["id"]=="expansionhunter-denovo"]
    provider,=[x for x in registry if x["id"]=="expansionhunter-denovo"]
    require(item["papers"]==["P179"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc=source["passages"][0]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="expansionhunter-denovo"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="expansionhunter-denovo" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P179 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],reported_version="0.9.0",comparison_version="0.9.0")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==186,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,expansionhunter_denovo_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="expansionhunter-denovo"]==[x for x in rows if x[key]!="expansionhunter-denovo"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="expansionhunter-denovo"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("ExpansionHunter Denovo repeat discovery and candidate review",census,DETAIL+" "+OVERVIEW+" "+NOTES["P179"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"ExpansionHunter Denovo",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
