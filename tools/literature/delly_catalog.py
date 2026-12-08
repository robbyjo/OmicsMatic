"""Publish validated DELLY operations and include the newly verified P082 Delly2 use."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import metilene_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "d04e8c6930f554779d3af4b5012a94a3aaf3400f"
SCIENCE = "e98eee49e31b15e8c408a08b9cd784a999930150"
DIR = "docs/literature/delly/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/delly/README.md", "src/main/java/org/jlinalg/cli/DellyCli.java"
NOTICE = "delly-notice"
NATIVE = ["delly somatic-filter","delly p042-filter"]
UPSTREAM = ["delly original-"+verb for verb in ("call","genotype","filter","merge")]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P042","P082"]
METHODS = {
    "P042":"Called somatic structural variants in breast cancers with DELLY 0.7.6. Tumor and normal read support, mapping quality and panel-of-normals allele frequency determined eligibility for manual review.",
    "P082":"The authors list Delly2 among their analysis programs. They attribute primary single-cell Strand-seq structural-variant calling to scTRIP.",
}
NOTES = {
    "P042":"The paper reports four inclusive thresholds. The released evidence does not specify how paired and split reads were combined, the full normal panel or the individual manual curation decisions.",
    "P082":"The release number and DELLY command are unspecified. The public supplement, README and eight analysis notebooks do not identify a DELLY-specific analysis. The primary Strand-seq findings are attributed to scTRIP.",
}
DETAIL = ("DELLY detects and genotypes structural variants from aligned reads. The original 0.7.6 adapter supports calling, targeted genotyping, merging and filtering. "
          "Two native Java filters implement the historical somatic evidence rule and the P042 postfilter.")
OVERVIEW = ("P042 reports 208,540 somatic structural variants in 1,364 breast cancers. Its two printed location categories sum to 208,254, leaving 286 unallocated. "
            "P082 lists Delly2 among the software used and attributes primary Strand-seq calling to scTRIP. In six independent tumor–normal cell-line pairs, 1,049 of 5,912 previously selected records passed the historical default filter. "
            "A separate GRCh38 population-frequency sensitivity matched 127 records. Seventeen met the four P042 gates with precision-dependent support and six with split-read support alone.")
ACTION = ("Use the reference assembly and contig names that match the alignments. Supply the actual tumor and control sample names. For historical refiltering use discovery input with explicit interval END values. Previously populated SOMATIC or RDRATIO tags can make the original 0.7.6 filter terminate. Preserve the supplied VCF and use an explicitly prepared copy. Modern BND and historical TRA labels differ. The 0.7.6 somatic filter uses split-read support at PRECISE sites and paired-end support elsewhere. "
          "For P042 choose a support convention and supply allele frequencies from a documented panel. Missing frequencies cannot be interpreted as zero. Inspect WARNINGS.md and evidence.tsv for unavailable inputs or unassessable sites. "
          "SKIP3 identifies a missing prerequisite. FAIL2 identifies an invalid or unsuccessful analysis.")
NEXT = ("**Next executable priority is Manta (P089).** The lymphoma study used Manta 1.4.0 to identify rearrangements involving BCL2 and MYC, applied default filtering and manually inspected candidates in IGV. "
        "The original release includes a matched human tumor/normal demonstration, and independent public cancer callsets support additional checks. "
        "Bionano Solve and Bionano Access each occur in P082 and P225. Their historical runtimes and applicable terms still need verification. Image Studio/Lite occurs in six papers and its current edition requires registration. "
        "[P089](https://doi.org/10.1038/s41588-023-01561-1) · [Manta 1.4.0 release](https://github.com/Illumina/manta/releases/tag/v1.4.0) · [Public paired human benchmark](https://doi.org/10.1186/s13059-022-02816-6)")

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
    intro=intro.replace("metilene/REGISTRY.json","delly/REGISTRY.json")
    headline=["**363 tool families**","126 native Java families","237 upstream integrations","202 missing labels","3,010 cataloged paper–tool observations","[Effective registry](delly/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is DELLY")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 203 ")]
    eta=old_eta
    for a,b in [("remaining 203 named tools","remaining 202 named tools"),("fixed list of 203 in about 3.1","fixed list of 202 in about 3.1"),
                ("2.0–6.8 weeks","2.0–6.7 weeks"),("equivalent to 7.7 weeks","equivalent to 7.6 weeks"),
                ("Of the 203 outstanding labels on December 8, 190","Of the 202 outstanding labels on December 8, 189")]:
        require(eta.count(a)==1,"Unexpected dated ETA marker: "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](delly/README.md)",OVERVIEW+" "+NOTES["P042"]+" "+NOTES["P082"]+" [Study validation](delly/PAPERS.md)",
                         ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","NATIVE.md","PAPERS.md","ORIGINAL.md","FILTER.md","BUILD.json","SOURCE-ROLES.json",
              "NATIVE-RESULTS.json","NATIVE-PACKAGE.json","NATIVE-REFERENCES.json","NATIVE-RETENTION.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-CONTROLS.json","ORIGINAL-PUBLICATION.json","ORIGINAL-RUNTIME.json","ORIGINAL-FILTER-PREFLIGHT.json","ORIGINAL-FILTER-RETENTION.json",
              "ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","STUDY-PUBLISHED.json","STUDY-SEQC2.json","STUDY-PANEL.json",
              "STUDY-NATIVE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json","STUDY-BCF-PATH.json",
              "FILTER-COMPARISON.json","FILTER-FINAL.json","FILTER-ORIGINAL.json","FILTER-PANEL.json","FILTER-SOURCES.json",
              "FILTER-REFERENCE.json","FILTER-RETENTION.json","FILTER-READBACK.json"}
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
            and [q["index"] for q in roles["source_roles"]["P042"]["passages"]]==[42]
            and [q["index"] for q in roles["source_roles"]["P082"]["passages"]]==[64,71],"Source-role audit incomplete")
    require(reports["ORIGINAL-RUNTIME.json"]["upstream_tag"]=="v0.7.6" and len(reports["ORIGINAL-COMPARISON.json"]["profiles"])==15
            and reports["ORIGINAL-CONTROLS.json"]["raw_decoded_complete_agreement"]
            and reports["ORIGINAL-RETENTION.json"]["all_members_fully_reread"],"Runtime invocation or comparison evidence incomplete")
    bridge=reports["NATIVE-PACKAGE.json"];earlier=bridge["earlier_jar_sha256"]
    require(bridge["qualified_jar_sha256"]==jar and bridge["changed_classes"]==["org/jlinalg/cli/DellyOriginal.class"]
            and bridge["packaged_classes_compared"]>1000 and reports["NATIVE-RESULTS.json"]["jar_sha256"]==jar,
            "Native class bridge and final independent numerical replay differ")
    guard=reports["ORIGINAL-FILTER-PREFLIGHT.json"]
    require(guard["qualified_jar_sha256"]==jar and len(guard["guarded_inputs"])>=4
            and all(r["exit"]==2 and r["source_filter_invocations"]==0 and not r["partial_bcf"] for r in guard["guarded_inputs"]),
            "Final source-compatible input preflight incomplete")
    study=reports["STUDY-PUBLISHED.json"];clinical=reports["STUDY-NATIVE.json"];panel=reports["STUDY-PANEL.json"]
    require(study["supplement"]["participants"]==1364 and study["publication"]["sv"]==208540 and study["publication"]["unallocated_difference"]==286,
            "P042 published denominator or category difference lost")
    require(clinical["status"]=="PASS" and clinical["jar_sha256"]==earlier and clinical["all_rows_checked"]==43966 and len(clinical["profiles"])==55
            and len(clinical["joint_replays"])==4 and reports["STUDY-SEQC2.json"]["table_s4_truth"]==1788
            and panel["normal_samples"]==20 and reports["STUDY-PRIVATE-RETENTION.json"]["all_members_verified_by_complete_readback"],
            "Study and independent panel checks incomplete")
    final=reports["FILTER-FINAL.json"];source=reports["FILTER-ORIGINAL.json"];checked=reports["FILTER-READBACK.json"]
    require(final["jar_sha256"]==jar and final["cohorts"]==reports["FILTER-COMPARISON.json"]["cohorts"] and len(final["cohorts"])==6
            and source["source_release"]=="0.7.6" and sum(c["input_records"] for c in source["cohorts"].values())==5912,
            "Independent matched-cell-line source or final release missing")
    require(checked["all_scientific_products_identical_after_private_readback"] and checked["final_jar_sha256"]==jar
            and checked["previous_jar_sha256"]==earlier and checked["raw_decision_rows"]==88680 and checked["paper_decision_rows"]==23648
            and checked["all_paper_decisions_tested_individually"] and set(checked["files_by_product"].values())=={114},
            "Final cohort scientific readback incomplete")
    cp=reports["FILTER-PANEL.json"]["cohorts"];rf=reports["FILTER-REFERENCE.json"];retained=reports["FILTER-RETENTION.json"]
    require(sum(c["matched_tested"] for c in cp.values())==127 and sum(c["matching"].get("exact",0) for c in cp.values())==2
            and rf["reference"]["full_readback"] and retained["complete_readback"] and retained["scientific_files"]==589,
            "External frequency or private retention evidence incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/delly/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"DELLY corpus re-audit differs")
    record=qualify()
    status="upstream-adapter-validated"
    item,=[x for x in tools if x["id"]=="delly"]
    provider,=[x for x in registry if x["id"]=="delly"]
    require(item["papers"]==["P042"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc=source["passages"][0]
        if pid=="P042":
            entry,=[r for r in paper["tools"] if r["tool_id"]=="delly"]
            review,=[r for r in ledger["reviews"] if r["tool_id"]=="delly" and r["pmcid"]==paper["pmcid"]]
            require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P042 source locator changed")
        else:
            require(not any(r["tool_id"]=="delly" for r in paper["tools"]),"P082 already present")
            common=dict(tool_id="delly",analysis_role="Software listed for single-cell structural-variant analysis",matched_text="Delly2",
                    evidence_paragraph_index=loc["index"],evidence_paragraph_sha256=loc["sha256"],evidence_section=loc["section"],
                    evidence_locator=paper["fulltext_url"]+" (section: "+loc["section"]+")")
            entry=dict(common,tool="DELLY",extraction_score=15,usage_context="software-list-declaration",review_status="usage-summary-reviewed; paper-wide-completeness-review-open",
                       version_reported_near_name=None,evidence_selection="individually-reviewed-paragraph")
            review=dict(common,pmcid=paper["pmcid"],doi=paper["doi"],version_reported=None)
            paper["tools"].append(entry);ledger["reviews"].append(review)
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],references=source["method_references"],
                reported_version="0.7.6" if pid=="P042" else None,comparison_version="0.7.6")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL,pattern=r"(?<![A-Za-z0-9_])(?:DELLY2?)(?![A-Za-z0-9_])")
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==189,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,delly_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="delly"]==[x for x in rows if x[key]!="delly"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="delly"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=1,newly_reviewed_paper_uses=["P082"],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("DELLY structural-variant calling and somatic filtering",census,DETAIL+" "+OVERVIEW+" "+NOTES["P082"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"DELLY",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
