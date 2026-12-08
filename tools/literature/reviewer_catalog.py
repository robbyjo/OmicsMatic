"""Qualify REViewer v0.2.7 repeat-pileup rendering and its three native review operations."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import re2c_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "2899d397eca70ab1512aabcfcc95bb8c0338a9bb"
SCIENCE = "50f6e81f77db8b503a16378711672d09e6b01d5b"
DIR = "docs/literature/reviewer/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/reviewer/README.md", "src/main/java/org/jlinalg/cli/ReViewerCli.java"
NOTICE = "reviewer-notice"
NATIVE = ["reviewer pileup-summary","reviewer graph-evidence","reviewer review-verdicts"]
UPSTREAM = ["reviewer original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P179"]
METHODS = {"P179":"Used REViewer v0.2.7 with ExpansionHunter to inspect the ZFHX3 repeat expansion and review its repeat structure in 300 in-house and 2,000 SweGen alleles."}
NOTES = {"P179":"The paper reports 90 exomes and 60 genomes in its in-house screen and 2,000 SweGen alleles. The published figures include eight forced-model expanded totals that exceed the corresponding short-read sizes. Four unforced panels match the four reported pairs. In a separate public control cohort, 77 of 78 alleles agreed with phased assembly on repeat length and ACT interruption position under either graph. The original individual graph alignments for the 2,300 screening alleles are unavailable."}
DETAIL = ("REViewer renders haplotype-resolved repeat pileups. The original v0.2.7 command implements P179’s figure generation. Native Java exports displayed repeat sizes and position-specific read evidence, summarizes ExpansionHunter graph alignments by node, and compares analysts’ verdicts with PCR.")
OVERVIEW = ("An independent comparison checked 163 actual SVGs, including 133 published human review challenges and five technical settings for six HG002 loci. Eight alleles at four distinct HG002 loci matched phased assembly truth. The method paper’s 1,596 analyst verdicts yielded 98 unanimous genotypes among 133. The chosen disease-repeat band matched the worksheet’s ExpansionHunter sizes for 114 of 133 genotypes. Nineteen differed, including 16 at TBP.")
ACTION = ("Supply one sample’s sorted, indexed ExpansionHunter graph BAM, its genotype VCF, the same catalog, genome assembly and reference index. Match the graph’s region-extension length. The HG002 PathAligner input required 750 bp. Using the renderer’s 1,000 bp default failed. Investigate missing mates, clipping, absent bands and insufficient spanning support. A gray base can be a mismatch or soft clip. Read counts summarize displayed alignments. Review multi-node loci by motif. At ZFHX3, compare an unforced graph with the ACT-interruption model before interpreting expanded-allele length. Compare uncertain or expanded alleles with orthogonal laboratory or phased long-read evidence. Keep tied manual votes and distinguish four-class from binary concordance. SKIP3 identifies unavailable prerequisites. FAIL2 identifies invalid input or an upstream failure.")
NEXT = ("**Next executable priority is Numbat (P117).** The adrenal study used haplotype-aware single-cell copy-number and clone inference. The original MIT-licensed R package has a public analysis workflow. Its methods paper compares expression- and allele-based calls with matched flow-sorted whole-genome sequencing in five myeloma specimens. "
        "Bionano Access and Solve cover two papers, but the historical installations still require verification. The standalone BCL Convert license limits eligible input to an instrument owned and operated by the licensee. "
        "[P117](https://doi.org/10.1038/s41588-026-02737-1) · [Numbat source](https://github.com/kharchenkolab/numbat) · [Public workflow](https://kharchenkolab.github.io/numbat/articles/numbat.html) · [Matched whole-genome benchmark](https://doi.org/10.1038/s41587-022-01468-y)")

def totals():
    old=prior.totals()
    return dict(old,upstream=old["upstream"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} upstream integrations","upstream"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]); require(intro.count(was)==1,"Unrecognized previous handover census")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("re2c/REGISTRY.json","reviewer/REGISTRY.json")
    headline=["**368 tool families**","127 native Java families","241 upstream integrations","197 missing labels","3,010 cataloged paper–tool observations","[Effective registry](reviewer/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Handover census and effective registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is REViewer")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 198 ")]
    eta=old_eta
    for a,b in [("remaining 198 named tools","remaining 197 named tools"),("fixed list of 198 in about 3.0","fixed list of 197 in about 3.0"),
                ("Of the 198 outstanding labels on December 8, 185","Of the 197 outstanding labels on December 8, 184"),
                ("equivalent to 7.5 weeks","equivalent to 7.4 weeks")]:
        require(eta.count(a)==1,"Unexpected dated ETA marker: "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands and assumptions](reviewer/README.md) · [Original visualization](reviewer/ORIGINAL.md)",OVERVIEW+" "+NOTES["P179"]+" [Study evidence](reviewer/PAPERS.md) · [Independent comparison](reviewer/REVIEW.md)",
                         ACTION,NEXT,*queue,eta,*history]).encode()

def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "NATIVE-COMPARISON.json","NATIVE-RETENTION.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","STUDY-PACKAGE.json",
              "STUDY-FIGURES.json","STUDY-CONTROLS.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json","ORIGINAL-RUNTIME.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json",
              "REVIEW-REFERENCES.json","REVIEW-RETENTION.json","REVIEW-DIRECT.json","REVIEW-PACKAGE.json"}
    require(required.issubset(names),"Missing scientific evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Current scientific record differs from freeze: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];jar=build["jar_sha256"];code=build["implementation_commit"]
    require(build["status"]=="PASS" and build["tests_passed"]>=13 and build["jar_bytes"]>0,"Packaged build missing")
    for stem,wanted in build["source_sha256"].items():
        f="src/main/java/org/jlinalg/cli/"+stem+".java"
        require(sha(raw_git(code,f))==wanted and (ROOT/f).read_bytes().replace(b"\r\n",b"\n")==raw_git(code,f).replace(b"\r\n",b"\n"),"Changed implemented source: "+f)
    roles=reports["SOURCE-ROLES.json"]; role=roles["source_roles"]["P179"]
    require(roles["status"]=="PASS" and roles["articles"]==250 and set(roles["source_roles"])=={"P179"} and
            [x["index"] for x in role["passages"]]==[6,7] and role["method_references"]==["bib18"],"Corpus audit differs")
    comp=reports["REVIEW-PACKAGE.json"];direct=reports["REVIEW-DIRECT.json"]
    require(comp["status"]==direct["status"]=="PASS" and comp["jar_sha256"]==jar and comp["total_plots"]==163
            and comp["verdicts"]==direct["verdicts"] and comp["verdicts"]["reviewer_verdicts"]==1596
            and comp["verdicts"]["publisher_S1_vs_figure_archive"]=={"equivalent":3325}
            and comp["verdicts"]["unanimous"]==98 and comp["verdicts"]["tied_modes"]==2
            and comp["plots"]["author"]["disease_band_genotype_differs_EH"]==19
            and comp["HG002_distinct_truth_loci"]==4 and comp["orthogonal_supplement"]["assembly_alleles_exact"]==66
            and all(x["all_table_cells_matched"]>0 for x in comp["plots"].values())
            and sum(x["all_table_cells_matched"] for x in comp["plots"].values())==481878 and comp["verdict_table_cells_compared"]==1676 and reports["REVIEW-RETENTION.json"]["scientific_files"]==818 and reports["REVIEW-RETENTION.json"]["all_members_fully_reread"]
            and len(reports["REVIEW-REFERENCES.json"]["references"])==1 and reports["REVIEW-REFERENCES.json"]["references"][0]["complete_readback"],
            "Method-study comparison or custody differs")
    native=reports["NATIVE-COMPARISON.json"]
    require(native["cases"]==13 and native["pileups"]==26 and native["original_metric_copy_agreements"]==26 and native["original_depth_agrees_at_reported_precision"]==26, "Versioned release comparison differs")
    for name in ("NATIVE-COMPARISON.json","ORIGINAL-COMPARISON.json","ORIGINAL-DIAGNOSTICS.json","STUDY-PACKAGE.json"):
        require(reports[name]["status"].startswith("PASS") and reports[name]["jar_sha256"]==jar,"Final qualification differs: "+name)
    study=reports["STUDY-PACKAGE.json"]["comparisons"]; figures=reports["STUDY-FIGURES.json"]
    require(set(study)=={"direct","split"} and all(p["profiles"]==p["identical_ZFHX3.svg"]==p["identical_phasing.tsv"]==p["identical_metrics.tsv"]==91 for p in study.values())
            and sum(p["independent_position_field_comparisons"] for p in study.values())==179112
            and sum(p["exact_nonmatch_events"] for p in study.values())==141014
            and (figures["short_read_REViewer_figures"],figures["printed_unit_labels_independently_verified"],figures["forced_graph_expanded_apparent_totals_larger_than_published_shortread_calls"],figures["unforced_diploid_matches_to_published_clinical_table"])==(12,40,8,4),
            "P179 figures or study-profile replay differs")
    require(reports["STUDY-PRIVATE-RETENTION.json"]["all_members_verified_by_complete_readback"] and
            reports["STUDY-PRIVATE-RETENTION.json"]["files"]==2106 and len(reports["STUDY-REFERENCES.json"]["objects"])==4
            and reports["ORIGINAL-RETENTION.json"]["fully_reread_members"]==78 and reports["ORIGINAL-DIAGNOSTICS.json"]["total"]==19,
            "Independent studies or diagnostic coverage differs")
    original=reports["ORIGINAL-COMPARISON.json"]
    require((len(original["profiles"]),original["figures"],original["metrics"],original["allele_depths"],original["identical_original_files"])==(7,32,37,70,46),"Original replay census differs")
    for name in ("ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json"):
        require(reports[name]["status"].startswith("PASS"),"Missing complete custody verification: "+name)
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)

def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/reviewer/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"REViewer corpus re-audit differs")
    record=qualify()
    status="upstream-adapter-validated"
    item,=[x for x in tools if x["id"]=="reviewer-str"]
    provider,=[x for x in registry if x["id"]=="reviewer-str"]
    require(item["papers"]==["P179"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc=source["passages"][0]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="reviewer-str"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="reviewer-str" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P179 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],reported_version="0.2.7",comparison_version="0.2.7")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==184,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,reviewer_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="reviewer-str"]==[x for x in rows if x[key]!="reviewer-str"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="reviewer-str"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("REViewer repeat pileups and manual review",census,DETAIL+" "+OVERVIEW+" "+NOTES["P179"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"REViewer",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
