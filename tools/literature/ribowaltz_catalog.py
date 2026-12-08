"""Qualify riboWaltz footprint offsets, periodicity and reading-frame workflows for P001."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(sys.getrecursionlimit(),3000))

import nichenet_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "8b1fbb462b21432061320a13036eb6eaafba1a53"
SCIENCE = "8eff44e4bc28631382a4fe825a7b2130e7719778"
DIR = "docs/literature/ribowaltz/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/ribowaltz/README.md", "src/main/java/org/jlinalg/cli/RibowaltzCli.java"
NOTICE = "ribowaltz-notice"
NATIVE = ["ribowaltz lengths","ribowaltz offsets","ribowaltz apply","ribowaltz profile"]
UPSTREAM = ["ribowaltz original"]
COMMANDS = NATIVE + UPSTREAM
PAPERS = ["P001"]
METHODS = {"P001":"P001 used riboWaltz to estimate ribosome footprint offsets and excluded read lengths that lacked triplet periodicity. The Methods and GEO processing record describe assigning A-sites before aggregating reads by codon in C. elegans."}
NOTES = {"P001":"P001 Extended Data Figure 1j labels P-sites. The downstream codon counts use A-sites, three nucleotides downstream in transcript orientation. The authentic four-replicate reanalysis recovers 15 of 20 printed offsets under automatic end selection, 17 with the 5′ end forced and 13 with the 3′ end forced. Applying the published offsets returns 292,160 verified placements in these samples. Of four Pearson correlations recalculated from the deposited counts, three match the printed rounding and the fourth is 0.92186 versus 0.921. The reporting summary offers custom code on request. The riboWaltz release, selected end and numerical periodicity cutoff were unspecified."}
DETAIL = "riboWaltz estimates length-specific P-site offsets and applies them to sense-strand transcriptome footprints. Native Java reads transcript BAMs or keyed reads, checks endpoint periodicity, estimates or accepts supplied offsets, and reports P-sites, A-sites, E-sites and frame counts. An adapter runs original R 2.0."
OVERVIEW = "Three independent source libraries gave exact original and Java offsets across 164 length rows and 124,634 assigned footprint occurrences at two flanking settings. All 162 corrected offset pairs shared between the original methods paper’s tables agree. Its table frame-zero medians are 57.90%, 52.13% and 39.40% across three tools. The prose gives 57.07%, 51.45% and 39.04%."
ACTION = "Use 1-based inclusive transcript coordinates, record the transcript release, read-length and stop-codon conventions, and distinguish P-sites from A-sites. Set --flanking explicitly when reproducing the paper (prose 9 nucleotides, R releases 1.0.0 and 2.0 default 6). Inspect empty length filters, offset bins without anchor reads and offsets too near an endpoint. SKIP3 identifies missing inputs or runtime. FAIL2 identifies invalid data, an empty required selection or an unsuccessful fit."
NEXT = "**Next executable priority is IsoQuant (P027).** P027 used long-read isoform assignment and retained observed splice sites in its correction settings. GPL-2.0 IsoQuant has a published mouse long-read benchmark and measured RNA spike-in data for checking transcript recovery and abundance. These inputs extend existing long-read alignment and transcript annotation. [P027](https://doi.org/10.1038/s41586-025-09853-8) · [IsoQuant source](https://github.com/ablab/IsoQuant) · [Methods benchmark](https://doi.org/10.1038/s41587-022-01565-y) · [Independent benchmark](https://doi.org/10.5281/zenodo.8180604)"


def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java families","native"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("nichenet/REGISTRY.json","ribowaltz/REGISTRY.json")
    headline=["**376 tool families**","132 native Java families","244 upstream integrations","189 missing labels","3,011 cataloged paper–tool observations","[Effective registry](ribowaltz/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is riboWaltz")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 190 ")]
    eta=old_eta
    for a,b in [("remaining 190 named tools","remaining 189 named tools"),("fixed list of 190 in about 2.9","fixed list of 189 in about 2.9"),("equivalent to 7.2 weeks if the net pace continues","equivalent to 7.1 weeks if the net pace continues"),("Of the 190 outstanding labels on December 8, 177","Of the 189 outstanding labels on December 8, 176")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](ribowaltz/README.md)",OVERVIEW+" "+NOTES["P001"]+" [Study validation](ribowaltz/PAPERS.md) · [Independent benchmark](ribowaltz/REVIEW.md) · [Published offset tables and Figure 4](ribowaltz/REVIEW-PUBLISHED.json)",ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    files=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in files if p.endswith((".md",".json",".tsv")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json",
              "STUDY-CODONS.json","STUDY-CORRELATIONS.json","STUDY-FIGURE.json","STUDY-ALIGNMENTS.json","STUDY-RUN-SOURCES.json","STUDY-PACKAGE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","NATIVE-RETENTION.json","NATIVE-COMPARISON.json"}
    require(required.issubset(names),"Missing frozen software or footprint evidence: "+str(required.difference(names)))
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
    for name,digest in build["packaged_resource_sha256"].items():
        require(sha(raw_git(code,"src/main/resources/"+name))==digest,"Released resource differs: "+name)

    n=reports["NATIVE-COMPARISON.json"];o=reports["ORIGINAL-COMPARISON.json"];diag=reports["ORIGINAL-DIAGNOSTICS.json"]
    require(all(x["jar_sha256"]==jar and x["status"]=="PASS" for x in [n,o,diag]),"Final native/original package mismatch")
    require(n["site_rows_compared_across_settings"]==551379 and n["mouse"]["status"]==n["yeast"]["status"]=="PASS","Native footprint comparison missing")
    require(len(o["profiles"])==10 and o["equivalent_tables"]==50 and o["total_table_fields"]==7454778 and len(diag["cases"])==9,
            "Original comparisons or diagnostic controls missing")
    require(reports["ORIGINAL-RETENTION.json"]["fully_reread"] and reports["NATIVE-RETENTION.json"]["full_readback"],"Original and native custody unverified")
    roles=reports["SOURCE-ROLES.json"]
    require(roles["articles"]==250 and set(roles["source_roles"])=={"P001"} and roles["source_roles"]["P001"]["role"]=="applied" and
            roles["source_roles"]["P001"]["method_references"]==["CR77"],"Corpus role mismatch")
    for name in required:
        if name.startswith("STUDY-") and name.endswith(".json"):
            require(reports[name]["status"].startswith("PASS"),"Missing P001 validation or custody: "+name)
    study=reports["STUDY-PACKAGE.json"];figure=study["profiles"]["figure"]["printed_offset_agreement"]
    require(study["status"]=="PASS_WITH_STUDY_LIMITS" and study["jar_sha256"]==jar and figure["matched"]==15 and figure["comparable_cells"]==20,"P001 figure measurements incomplete")
    require(study["published_offset_apply"]["site_rows"]==292160 and study["published_offset_apply"]["all_source_offset_and_A_site_arithmetic_exact"] and reports["STUDY-PRIVATE-RETENTION.json"]["full_member_sha256_readback"],"Published-offset application or full study custody incomplete")
    rev=reports["REVIEW-COMPARISON.json"];f=reports["REVIEW-PUBLISHED.json"]
    require(rev["status"]=="PASS_WITH_PUBLISHED_SUBSAMPLE_DIFFERENCES" and rev["jar_sha256"]==jar and len(rev["profiles"])==6 and
            rev["total_comparisons"]=={"offsets_rows":164,"field_comparisons":1383736,"sites_rows":124634,"frames_rows":1836,"region-frames_rows":54} and
            all(p["table_equivalence"]["offsets"]["max_abs_difference"]==p["table_equivalence"]["sites"]["max_abs_difference"]==0 for p in rev["profiles"].values()),
            "Measured brain and MCF-7 comparisons incomplete")
    require(f["status"]=="PASS_WITH_SOURCE_DISCREPANCIES" and f["datasets"]==7 and sum(x["shared_offsets_equal"] for x in f["length_comparisons"].values())==162 and
            f["reconstructed_table_medians"]==[57.90,52.13,39.40,.84,.65,.68] and f["printed_tables_and_prose_equal"]==1,
            "Published offsets, medians or Figure 4 differ")
    require(reports["REVIEW-RETENTION.json"]["full_member_readback"] and reports["REVIEW-RETENTION.json"]["archived_files"]==116 and
            len(reports["REVIEW-REFERENCES.json"]["objects"])==5 and all(x["full_readback"] for x in reports["REVIEW-REFERENCES.json"]["objects"]),"Independent custody unverified")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/ribowaltz/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"riboWaltz corpus re-audit differs")
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="ribowaltz"]
    provider,=[x for x in registry if x["id"]=="ribowaltz"]
    require(item["papers"]==["P001"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc,=[q for q in source["passages"] if q["index"]==37]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="ribowaltz"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="ribowaltz" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P001 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],source_locator="P001 ¶37")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==176,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,ribowaltz_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="ribowaltz"]==[x for x in rows if x[key]!="ribowaltz"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="ribowaltz"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("riboWaltz P-site offsets and periodicity",census,DETAIL+" "+OVERVIEW+" "+NOTES["P001"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"riboWaltz",notice))
    label="Published offset tables and Figure 4"
    for path in META[3:7]:
        marker=f"[Command and comparison results](../../{GUIDE})"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,marker+" · ["+label+"](../ribowaltz/REVIEW-PUBLISHED.json)",1).encode()
    for path in META[8:]:
        marker=">Command and study roles</a></aside>"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,'>Command and study roles</a> · <a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/ribowaltz/REVIEW-PUBLISHED.json">'+label+'</a></aside>',1).encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
