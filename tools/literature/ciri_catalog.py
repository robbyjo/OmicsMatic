"""Qualify CIRI2 discovery and CIRIquant junction quantification and matrix extraction."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(sys.getrecursionlimit(),3000))

import star_fusion_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "3184f8f7187f08ca6ad8fc12347c490463197f65"
SCIENCE = "c1073b337d71e110feabc421a93e9c01d58afe80"
DIR = "docs/literature/ciri/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/ciri/README.md", "src/main/java/org/jlinalg/cli/CiriCli.java"
NOTICE = "ciri-notice"
FAMILIES = ["ciri2","ciriquant"]
STATUSES = {"ciri2":"upstream-adapter-validated","ciriquant":"native-subset-validated"}
FAMILY_NATIVE = {"ciri2":["ciri cortex-candidates"],"ciriquant":["ciri quantify","ciri matrix","ciri cohort-overlap"]}
FAMILY_ORIG = {"ciri2":["ciri detect-original"],"ciriquant":["ciri quantify-original"]}
NATIVE = [op for fid in FAMILIES for op in FAMILY_NATIVE[fid]]
UPSTREAM = [op for fid in FAMILIES for op in FAMILY_ORIG[fid]]
COMMANDS = NATIVE + UPSTREAM
PAPERS = ["P183"]
METHODS = {"ciri2":"P183 used CIRI2 to detect candidate back-splice junctions in cortical RNA and to count junction reads in the single-end MSBB cohort.",
           "ciriquant":"P183 used CIRIquant to quantify circular RNA in paired-end cohorts by realigning reads to pseudo-circular references and estimating junction expression and circular-to-linear ratios."}
NOTES = {"ciri2":"P183 used CIRI2 counts for the single-end MSBB cohort. The other cohorts with paired-end reads could use CIRIquant.",
         "ciriquant":"The published exclusive cortex counts give 24,243 circles across five cohorts and 18,241 in at least two. Removing the MSBB-only category gives 24,215. The paper reports 23,548 tested circles. The release does not identify the 667 individual exclusions."}
DETAILS = {"ciri2":"The original CIRI2 2.0.6 caller detects circular RNA junctions from alignments. Java applies the cortex study’s separate candidate filter to the resulting calls.",
           "ciriquant":"Java reproduces CIRIquant 1.1.3 junction counting from the genomic and pseudo-circular alignments and combines per-library GTFs into BSJ and junction-ratio matrices. The original paired-read workflow also runs through the adapter."}
DETAIL = " ".join(DETAILS.values())
OVERVIEW = "The independent 40-library heart dataset contains 134,712 observed junctions. Requiring five supporting reads in at least 20 libraries recovered the published 1,500 circles. All 16 native matrices and metadata tables matched the original helper byte for byte. The methods paper’s quantitative RT-PCR comparison reported a correlation of −0.79 across six fetal tissues."
ACTION = "Supply matching candidate, genome and circular-junction alignments with original identifiers and 1-based inclusive coordinates. Keep paired-end CIRIquant and single-end CIRI2 evidence separate. Preserve candidate order for overlapping forward-junction assignments. For recurrence, include every assayed library and state the minimum read count and inclusive or strict prevalence threshold. Missing GTF circle rows become zero in the combined matrices. SKIP3 identifies unavailable inputs or tools. FAIL2 identifies invalid inputs or a failed analysis."
NEXT = "**Next executable priority is IBDseq (P078).** The study compares identity-by-descent segment detection on measured human genotypes across sequencing depths. The authors distribute r1206 as a Java executable and source under Apache 2.0, with MIT notices for some SAMtools files. The existing P078 evidence preserves the published precision and recall data. [P078](https://doi.org/10.1038/s41588-023-01582-w) · [IBDseq r1206](https://faculty.washington.edu/browning/ibdseq.html) · [Method paper](https://doi.org/10.1016/j.ajhg.2013.09.014)"


def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+2,missing_labels=old["missing_labels"]-2)


def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java families","native"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("star-fusion/REGISTRY.json","ciri/REGISTRY.json")
    headline=[f'**{n["scoped_families"]} tool families**',f'{n["native"]} native Java families',f'{n["upstream"]} upstream integrations',f'{n["missing_labels"]} missing labels',"3,011 cataloged paper–tool observations","[Effective registry](ciri/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is CIRI2")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 186 ")]
    eta=old_eta;m=n["missing_labels"]
    for a,b in [("remaining 186 named tools",f"remaining {m} named tools"),("fixed list of 186 in about 2.8",f"fixed list of {m} in about {m/66:.1f}"),("1.8–6.2 weeks",f"{m/103:.1f}–{m/30:.1f} weeks"),("equivalent to 7.0 weeks",f"equivalent to {m/26.5:.1f} weeks"),("Of the 186 outstanding labels on December 8, 173",f"Of the {m} outstanding labels on December 8, {173-len(FAMILIES)}")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](ciri/README.md)",OVERVIEW+" "+" ".join(NOTES[k] for k in FAMILIES)+" [Study roles](ciri/PAPERS.md) · [Independent benchmark](ciri/REVIEW.md) · [Cardiac abundance and prevalence filter](ciri/REVIEW-HEART-PUBLISHED.json)",ACTION,NEXT,*queue,eta,*history]).encode()




def qualify():
    files=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in files if p.endswith((".md",".json",".tsv")) and "CLEANUP" not in p)
    required={"README.md","MATRIX.md","NATIVE.md","ORIGINAL.md","PAPERS.md","REVIEW.md","BUILD.json","BUILD-NATIVE.json","SOURCE-ROLES.json",
              "REVIEW-FINAL.json","REVIEW-PUBLISHED.json","REVIEW-CARDIAC.json","REVIEW-HEART-PUBLISHED.json","REVIEW-COHORT.json","REVIEW-MATRIX.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json",
              "STUDY-PUBLICATION.json","STUDY-FIGURE.json","STUDY-CELLS.json","STUDY-PRIVATE-RETENTION.json","STUDY-REFERENCES.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","ORIGINAL-RESTORE.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","PACKAGE-COMPARISON.json","NATIVE-RETENTION.json","NATIVE-COMPARISON.json"}
    require(required.issubset(names),"Missing required frozen evidence "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Scientific evidence differs: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];code=build["implementation_commit"];jar=build["jar_sha256"]
    require(build["status"]=="PASS" and build["tests_passed"]>=19 and build["jar_bytes"]>0,"Missing qualified release")
    for name,digest in build["source_sha256"].items():
        require(sha(raw_git(code,"src/main/java/org/jlinalg/cli/"+name+".java").replace(b"\r\n",b"\n"))==digest,"Released source differs: "+name)
    early=reports["BUILD-NATIVE.json"];classes=build["packaged_class_sha256"];old=early["packaged_class_sha256"]
    changed={k for k in set(classes)|set(old) if classes.get(k)!=old.get(k)}
    require(changed=={"org/jlinalg/cli/CiriCli.class","org/jlinalg/cli/CiriOriginal.class"},"Unexpected changes between numerical and final packages")
    roles=reports["SOURCE-ROLES.json"]
    require(roles["status"]=="PASS" and roles["articles"]==250 and set(roles["source_roles"])=={"P183"} and roles["source_roles"]["P183"]["method_references"]==["bib28","bib30"],"Corpus role audit differs")
    f=reports["REVIEW-FINAL.json"]
    require(f["status"]=="PASS" and f["previous_jar_sha256"]==early["jar_sha256"] and f["jar_sha256"]==jar and f["complete_scientific_products"]==40 and f["direct_original_matrix_products"]==16 and len(f["profiles"])==10,"Final-package native replay incomplete")
    for name in ("REVIEW-MATRIX.json","REVIEW-COHORT.json","REVIEW-HEART-PUBLISHED.json","STUDY-FIGURE.json","STUDY-CELLS.json","NATIVE-COMPARISON.json","ORIGINAL-COMPARISON.json"):
        r=reports[name];require(r["status"].startswith("PASS") and r["jar_sha256"] in {jar,f["previous_jar_sha256"]},"Missing qualified numerical comparison "+name)
    require(reports["REVIEW-CARDIAC.json"]["circles"]==134712 and len(reports["REVIEW-COHORT.json"]["profiles"])==5,"Missing observed cohort checks")
    heart=reports["REVIEW-HEART-PUBLISHED.json"];s3=reports["STUDY-PUBLICATION.json"]["s3d"]
    require(heart["native_four_tables_checked"] and heart["exact_identifier_matches"]==1500 and heart["s5a_p_lt_point05_s5b_intersection"]==213 and heart["same_with_s5b_intersection"]==185,"Cardiac worksheet identity or threshold changed")
    require([s3[k] for k in ("five_cohort_union","in_at_least_two","in_all_five","four_cohort_union_from_figure","reported_four_cohort_eqtl_input")]==[24243,18241,4386,24215,23548],"Released cortex counts differ")
    m=reports["REVIEW-MATRIX.json"]["profiles"]
    require(len(m)==4 and all(v["full_csv_bytes_equal"] for v in m.values()),"Missing original per-library matrix checks")
    require(all(x["full_readback"] for x in reports["REVIEW-REFERENCES.json"]["objects"]) and reports["REVIEW-RETENTION.json"]["all_members_fully_reread"],"Complete benchmark readback absent")
    n=reports["NATIVE-COMPARISON.json"]
    require(len(n["libraries"])==2 and sum(len(v["comparisons"]) for v in n["libraries"])==10,"Missing paired-alignment comparison")
    o=reports["ORIGINAL-COMPARISON.json"]
    require(len(o["detected_profiles"])==4 and len(o["quantified_profiles"])==7 and all(v["scientific_rows_equal"] for v in o["detected_profiles"]) and all(v["all_reported_fields_equal"] for v in o["quantified_profiles"]),"Missing release detection or quantification profiles")
    for name in ["ORIGINAL-RESTORE.json","ORIGINAL-REFERENCES.json","NATIVE-RETENTION.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json"]:
        require(reports[name]["status"].startswith("PASS"),"Recovery or diagnostic evidence missing: "+name)
    package=reports["PACKAGE-COMPARISON.json"]
    require(package["final_jar"]==jar and package["native_study_jar"]==early["jar_sha256"] and set(package["changed_members"])==changed and package["identical_members"]+2==package["all_members"],"Missing complete two-release JAR comparison")
    require(reports["ORIGINAL-RETENTION.json"]["all_members_reread"],"Original source outputs were not fully recovered")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/ciri/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"CIRI corpus re-audit differs")
    record=qualify();groups=[]
    paper,=[p for p in papers if p["paper_id"]=="P183"]
    source=scan["source_roles"]["P183"]
    loc,=[q for q in source["passages"] if q["index"]==10]
    for fid in FAMILIES:
        status=STATUSES[fid]
        item,=[x for x in tools if x["id"]==fid]
        provider,=[x for x in registry if x["id"]==fid]
        require(item["papers"]==PAPERS and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
        event,=[r for r in paper["tools"] if r["tool_id"]==fid]
        review,=[r for r in ledger["reviews"] if r["tool_id"]==fid and r["pmcid"]==paper["pmcid"]]
        require(event["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P183 source locator changed")
        for row in [event,review]:
            row.update(use_summary=METHODS[fid],implementation_scope_note=NOTES[fid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[fid],
                references=["bib28"] if fid=="ciri2" else ["bib30"],source_locator="P183 ¶9–10" if fid=="ciri2" else "P183 ¶10")
        for row in [provider,item]:row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
        entry=ENTRY if fid=="ciriquant" else "src/main/java/org/jlinalg/cli/CiriOriginal.java"
        kinds=FAMILY_NATIVE[fid];original=FAMILY_ORIG[fid]
        provider.update(current_coverage=status,existing_source=entry,coverage_note=DETAILS[fid])
        item.update(provider,implementation_status=status,implementation_source=entry,implementation_scope=DETAILS[fid],validation_note=ACTION,
                    public_commands=kinds+original,native_commands=kinds,upstream_commands=original,current_qualification=SCOPE,
                    public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                    current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage={"P183":NOTES[fid]},papers=PAPERS,paper_count=len(PAPERS),
                    new_scoped_integration_credit=1,new_native_family_credit=int(fid=="ciriquant"),new_upstream_family_credit=int(fid=="ciri2"))
        groups.append((item,{"P183":METHODS[fid]}))
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==173-len(FAMILIES),"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,ciri_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key] not in FAMILIES]==[x for x in rows if x[key] not in FAMILIES],"Unrelated record changed: "+path)
    def other(rows):return [dict(p,tools=[r for r in p["tools"] if r["tool_id"] not in FAMILIES]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,family_statuses=STATUSES,status="validated",previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes={f:NOTES[f] for f in FAMILIES},
                  covered_families=FAMILIES,qualified_family_credit=len(FAMILIES),new_native_family_credit=1,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("CIRI2 discovery and CIRIquant junction quantification",census,DETAIL+" "+OVERVIEW+" "+" ".join(NOTES[k] for k in FAMILIES),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    label="Cardiac abundance and prevalence filter"
    for path in META[3:7]:
        marker=f"[Command and comparison results](../../{GUIDE})"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,marker+" · ["+label+"](../ciri/REVIEW-HEART-PUBLISHED.json)",1).encode()
    for path in META[8:]:
        marker=">Command and study roles</a></aside>"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,'>Command and study roles</a> · <a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/ciri/REVIEW-HEART-PUBLISHED.json">'+label+'</a></aside>',1).encode()
    old_warning = "No CIRIquant pseudo-reference or StringTie quantifier is supplied."
    aligned = ("Use ciri quantify-original for CIRIquant pseudo-reference realignment. "
               "Standalone HISAT2 requires a separate quantifier for StringTie analysis.")
    for p in (META[4],META[9]):
        text=after[p].decode()
        require(text.count(old_warning)==1,"Standalone HISAT2 warning changed in "+p)
        after[p]=text.replace(old_warning,aligned).encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
