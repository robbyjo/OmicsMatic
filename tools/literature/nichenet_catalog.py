"""Qualify NicheNet expression, ligand activity, target and receptor workflows for P005."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(sys.getrecursionlimit(),3000))

import lcv_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "0a530dc7abb96d03bd6c74e25240a71ec895b180"
SCIENCE = "084f764bce60c61fcd60a49b708eba45bfe70115"
DIR = "docs/literature/nichenet/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/nichenet/README.md", "src/main/java/org/jlinalg/cli/NichenetCli.java"
NOTICE = "nichenet-notice"
NATIVE = ["nichenet expressed","nichenet candidates","nichenet activity"]
UPSTREAM = ["nichenet original"]
COMMANDS = NATIVE + UPSTREAM
PAPERS = ["P005"]
METHODS = {"P005":"P005 ranked candidate astrocyte ligands using receiver signatures from mouse spinal cord after injury. The four panels in Figure 2h and Extended Data Figure 4k,l,s report Pearson correlation, AUROC and AUPR for microglial, neuronal and endothelial receiver populations."}
NOTES = {"P005":"The four P005 source tables contain 85 ligand rows. Six Figure 2h Pearson entries are tenfold larger in the worksheet than in the printed figure. The Extended Data 4s worksheet names vGM3 while its title and caption name vGM2. The historical prior recovers all eight Figure 2h candidates when Cyr61 is mapped to Ccn1. Two workbooks permute three sender-expression labels. Both assignments retain all eight printed ligands. Exact historical priors and receiver backgrounds remain unresolved."}
DETAIL = "NicheNet ranks ligand activities against an observed receiver gene set. Native Java detects expressed genes, intersects sender and receiver lists with ligand–receptor pairs, computes four activity measures and exports weighted target and receptor links. An adapter also runs the original R package."
OVERVIEW = "Across 15 independent profiles, native and original software agreed on 845 ranked ligands and 3,380 activity values. The original methods paper’s tumor analysis reproduced 524 published activity values and 310 tumor-by-gene means. In 14 separate validation contrasts, the released model differed from the printed target AUROCs by 0.000776 to 0.0476."
ACTION = "Use matching, case-sensitive gene identifiers across the expression data, model and network. Record the species, prior release, ligand rank metric, receiver background and aliases. Keep AUROC, trapezoidal AUPR and prevalence-corrected AUPR separate. Inspect ties, NA target rows and nondetectable receptors. Treat retrospective rankings as associations. SKIP3 identifies unavailable required inputs or an unavailable original runtime. FAIL2 identifies invalid data or a failed run."
NEXT = "**Next executable priority is riboWaltz (P001).** P001 used fragment-length-specific ribosome P-site offsets and three-nucleotide periodicity to select footprint lengths. The MIT-licensed R package and the original benchmark’s seven measured ribosome-profiling datasets across yeast, mouse and human support direct comparison of offsets and frame fractions. The operation extends existing alignment and transcript-annotation workflows. [P001](https://doi.org/10.1038/s41586-025-10058-2) · [riboWaltz source](https://github.com/LabTranslationalArchitectomics/riboWaltz) · [Published validation](https://doi.org/10.1371/journal.pcbi.1006169)"


def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java families","native"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("lcv/REGISTRY.json","nichenet/REGISTRY.json")
    headline=["**375 tool families**","131 native Java families","244 upstream integrations","190 missing labels","3,011 cataloged paper–tool observations","[Effective registry](nichenet/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is NicheNet")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 191 ")]
    eta=old_eta
    for a,b in [("remaining 191 named tools","remaining 190 named tools"),("fixed list of 191 in about 2.9","fixed list of 190 in about 2.9"),("1.9–6.4 weeks","1.8–6.3 weeks"),("Of the 191 outstanding labels on December 8, 178","Of the 190 outstanding labels on December 8, 177")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](nichenet/README.md)",OVERVIEW+" "+NOTES["P005"]+" [Study validation](nichenet/PAPERS.md) · [Independent benchmark](nichenet/REVIEW.md) · [Published activities and figure sources](nichenet/REVIEW-PUBLISHED.json)",ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    files=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in files if p.endswith((".md",".json",".tsv")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json","REVIEW-PUBLICATION-SOURCES.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json",
              "STUDY-PUBLISHED.json","STUDY-MICROGLIA.json","STUDY-FIGURE.json","STUDY-SENDERS.json","STUDY-SOURCE.json","STUDY-PACKAGE.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","NATIVE-RETENTION.json","NATIVE-COMPARISON.json"}
    require(required.issubset(names),"Missing frozen software or ligand-activity evidence: "+str(required.difference(names)))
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
    require(all(x["jar_sha256"]==jar and x["status"]=="PASS" for x in [n,o,diag]),"Final native/original NicheNet package mismatch")
    require(len(n["native_vs_original"])>=2 and n["expression"]["status"]=="PASS" and n["candidate_checks"] and len(o["profiles"])==8 and
            o["total_numeric_checks"]==2708 and len(diag["cases"])==12 and diag["duplicated_response_matches_original"],
            "Native and original expression, candidate or activity qualification incomplete")
    require(reports["ORIGINAL-RETENTION.json"]["fully_reread"] and reports["NATIVE-RETENTION.json"]["full_readback"],"Original/native custody unverified")
    roles=reports["SOURCE-ROLES.json"]
    require(roles["articles"]==250 and {k:v["role"] for k,v in roles["source_roles"].items()}==
            {"P005":"applied","P069":"cited_prior_method","P160":"unrelated_phrase"} and roles["source_roles"]["P005"]["method_references"]==["CR30"],"Corpus role mismatch")
    study=reports["STUDY-PUBLISHED.json"];s=reports["STUDY-PACKAGE.json"];micro=reports["STUDY-MICROGLIA.json"]
    require(study["full_published_ligand_rows"]==85 and set(study["panels"])=={"F2h","ED4k","ED4l","ED4s"} and s["jar_sha256"]==jar and
            len(s["directional_fits"])==16 and s["measured_control"]["exact_detection_rows"]==32285 and
            reports["STUDY-FIGURE.json"]["status"]=="PASS_WITH_LITERAL_SOURCE_DISCREPANCY" and micro["status"]=="PASS_WITH_STUDY_LIMITS" and reports["STUDY-SENDERS.json"]["status"]=="PASS_WITH_LABEL_DISCREPANCY","P005 panels or source discrepancies missing")
    for name in required:
        if name.startswith("STUDY-") and name.endswith(".json"):
            require(reports[name]["status"].startswith("PASS"),"Missing P005 validation or source custody: "+name)
    rev=reports["REVIEW-COMPARISON.json"];f=reports["REVIEW-PUBLISHED.json"];h=f["hnscc"]
    require(rev["status"]=="PASS" and rev["jar_sha256"]==jar and rev["total_profiles"]==15 and rev["activity_rows"]==845 and rev["activity_values"]==3380 and
            rev["weighted_receptor_links"]==111 and rev["target_links_including_missing"]==1586 and rev["response_memberships"]==224379 and
            rev["all_ranks_and_memberships_match"],"Method-paper software benchmarks incomplete")
    require(f["status"]=="PASS_WITH_PUBLISHED_BENCHMARK_DIFFERENCES" and f["compared_noninfectious_conditions"]==14 and h["tested_ligands"]==131 and
            h["four_table_S5_metrics"]==524 and h["recovered_weight_cells"]+h["omitted_cells"]==620 and h["omitted_all_zero"] and h["measured_tumor_gene_means"]==310,
            "Published target, receptor or measured expression comparisons incomplete")
    require(reports["REVIEW-RETENTION.json"]["complete_member_readback"] and reports["REVIEW-RETENTION.json"]["members"]==219 and
            len(reports["REVIEW-REFERENCES.json"]["objects"])==6 and all(x["full_readback"] for x in reports["REVIEW-REFERENCES.json"]["objects"]),
            "Independent reference or result custody incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/nichenet/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"NicheNet corpus re-audit differs")
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="nichenet"]
    provider,=[x for x in registry if x["id"]=="nichenet"]
    require(item["papers"]==["P005"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc,=[q for q in source["passages"] if q["index"]==58]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="nichenet"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="nichenet" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P005 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],source_locator="P005 ¶58")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==177,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,nichenet_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="nichenet"]==[x for x in rows if x[key]!="nichenet"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="nichenet"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("NicheNet ligand activity",census,DETAIL+" "+OVERVIEW+" "+NOTES["P005"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"NicheNet",notice))
    label="Published activities and figure sources"
    for path in META[3:7]:
        marker=f"[Command and comparison results](../../{GUIDE})"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,marker+" · ["+label+"](../nichenet/REVIEW-PUBLISHED.json)",1).encode()
    for path in META[8:]:
        marker=">Command and study roles</a></aside>"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,'>Command and study roles</a> · <a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/nichenet/REVIEW-PUBLISHED.json">'+label+'</a></aside>',1).encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
