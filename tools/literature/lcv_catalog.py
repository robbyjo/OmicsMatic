"""Qualify LCV genetic causality estimation for P131 and independent GWAS benchmarks."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys

sys.setrecursionlimit(max(sys.getrecursionlimit(),3000))

import tissue_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "4efa71f74f9a44563096fbec5a8e9af0d4d89a38"
SCIENCE = "1a9658c1c9ff90ec5a30f2988b5c2c96f1f6a452"
DIR = "docs/literature/lcv/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/lcv/README.md", "src/main/java/org/jlinalg/cli/LcvCli.java"
NOTICE = "lcv-notice"
NATIVE = ["lcv harmonize","lcv fit"]
UPSTREAM = ["lcv original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P131"]
METHODS = {"P131":"P131 estimated the genetic causality proportion using major depressive disorder as trait one and a four-disorder gastrointestinal genetic factor as trait two. The reported GCP was +0.23 (SE 0.09, P = 0.01), below the authors’ absolute GCP threshold of 0.6."}
NOTES = {"P131":"P131 describes a posterior median. The public RunLCV program returns a posterior mean. The article does not release its exact first-order factor summary statistics and paired input. Six sensitivity runs used four component traits, two alternative composites and public PGC depression data excluding 23andMe. All 60 fitted statistics were compared with original R."}
DETAIL = "LCV estimates the genetic causality proportion for two GWAS using mixed fourth moments, LD scores and a block jackknife. Native Java harmonizes effect alleles and fits the model. The original command runs a separately supplied R installation."
OVERVIEW = "All 100 scalar statistics from ten lipid and coronary disease runs agreed with original R. The authors’ premerged LDL data (1,037,026 SNPs) reproduce the printed GCP 0.87 and P = 3.6 × 10⁻⁵⁷. Their separate Zenodo inputs (1,028,011 SNPs) give GCP 0.86551 and P = 3.04 × 10⁻⁵⁷. Eight of the original method paper’s 30 lead pairs have P values floored at 10⁻²⁰ in Supplementary Table 12."
ACTION = "Use matching genome builds, trait order, effect alleles and European LD scores for the published benchmarks. Review palindromic, unmatched and duplicate variants. Check genetic correlation, trait heritability Z-scores, intercepts and block count before interpreting direction. Record the significance threshold used for regression. Morrison et al. used 30. Keep the premerged RDS and the Zenodo reconstruction distinct. GCP measures relative genetic causality under a single-latent-variable model. SKIP3 identifies missing inputs or a missing original installation. FAIL2 identifies invalid data or execution failures."
NEXT = "**Next executable priority is NicheNet (P005).** P005 used NicheNet to study communication between astrocytes and microglia in mouse spinal cord. Its GPL-3 R package, original benchmark and CC BY 4.0 human and mouse ligand–target models support independent validation. [P005](https://doi.org/10.1038/s41586-025-09887-y) · [NicheNet source](https://github.com/saeyslab/nichenetr) · [Original benchmark](https://doi.org/10.5281/zenodo.3260758) · [Ligand–target resources](https://doi.org/10.5281/zenodo.7074291)"


def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java families","native"),("{} missing labels","missing_labels"),("{:,} cataloged paper–tool observations","observations")]:
        was=template.format(old[key]);require(intro.count(was)==1,"Unexpected previous handover count")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("tissue/REGISTRY.json","lcv/REGISTRY.json")
    headline=["**374 tool families**","130 native Java families","244 upstream integrations","191 missing labels","3,011 cataloged paper–tool observations","[Effective registry](lcv/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Final handover counts or registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is LCV")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 192 ")]
    eta=old_eta
    for a,b in [("remaining 192 named tools","remaining 191 named tools"),("fixed list of 192 in about 2.9","fixed list of 191 in about 2.9"),("Of the 192 outstanding labels on December 8, 179","Of the 191 outstanding labels on December 8, 178"),("equivalent to 7.3 weeks if the net pace continues","equivalent to 7.2 weeks if the net pace continues")]:
        require(eta.count(a)==1,"Unknown previous ETA "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Dated ETA links changed")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](lcv/README.md)",OVERVIEW+" "+NOTES["P131"]+" [Study validation](lcv/PAPERS.md) · [Independent lipid and coronary GWAS](lcv/REVIEW.md) · [Published method and comparator tables](lcv/REVIEW-PUBLISHED.json)",
                         ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    files=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in files if p.endswith((".md",".json",".tsv")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "REVIEW-PUBLISHED.json","REVIEW-COMPARISON.json","REVIEW-ALIGN.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json",
              "STUDY-PUBLISHED.json","STUDY-INPUTS.json","STUDY-PACKAGE.json","STUDY-FINAL-REPLAY.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json",
              "ORIGINAL-COMPARISON.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","ORIGINAL-DIAGNOSTICS.json","ORIGINAL-RUNTIME.json","NATIVE-RETENTION.json","NATIVE-COMPARISON.json"}
    require(required.issubset(names),"Missing frozen software or GWAS evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        b=raw_git(SCIENCE,DIR+name)
        require(b.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Scientific evidence differs: "+name)
        hashes[name]=sha(b)
        if name.endswith(".json"):reports[name]=json.loads(b)
    build=reports["BUILD.json"];code=build["implementation_commit"];jar=build["jar_sha256"]
    require(build["status"]=="PASS" and build["tests_passed"]>=11 and build["jar_bytes"]>0,"Packaged build missing")
    for name in build["source_sha256"]:
        source="src/main/java/"+name+".java"
        require(sha(raw_git(code,source).replace(b"\r\n",b"\n"))==build["source_sha256"][name],"Released source differs: "+name)
    for name,digest in build["packaged_resource_sha256"].items():
        require(sha(raw_git(code,"src/main/resources/"+name))==digest,"Released resource differs: "+name)
    n=reports["NATIVE-COMPARISON.json"];o=reports["ORIGINAL-COMPARISON.json"];diag=reports["ORIGINAL-DIAGNOSTICS.json"]
    require(all(x["jar_sha256"]==jar and x["status"]=="PASS" for x in [n,o,diag]),"Final LCV package mismatch")
    require(len(n["profiles"])==6 and n["aligned_variants"]==990725 and n["grid"] and n["jackknife"] and len(o["profiles"])==6 and
            o["total_scalar_comparisons"]==60 and len(diag["cases"])==13 and diag["quoted_unquoted_fitted_table_byte_identical"],
            "Native and original genome-wide qualification incomplete")
    require(reports["ORIGINAL-RETENTION.json"]["fully_reread"] and reports["NATIVE-RETENTION.json"]["full_readback"],"Original/native custody unverified")
    roles=reports["SOURCE-ROLES.json"]
    require(roles["articles"]==250 and set(roles["source_roles"])=={"P131","P160"} and roles["source_roles"]["P131"]["role"]=="applied" and
            roles["source_roles"]["P131"]["method_references"]==["CR34"] and roles["source_roles"]["P160"]["role"]=="unrelated_abbreviation","Corpus role mismatch")
    pub=reports["STUDY-PUBLISHED.json"]["supplement"]; final=reports["STUDY-FINAL-REPLAY.json"]
    require(pub["gcp"]==.23 and pub["posterior_se"]==.09 and pub["p_gcp_zero"]==.01 and not pub["passes_study_absolute_gcp_gt_0_6"],"P131 estimate or cutoff mismatch")
    require(final["n_profiles"]==6 and final["parameter_estimates"]==60 and final["jar_sha256"]==jar and reports["STUDY-PACKAGE.json"]["n_profiles"]==6 and reports["STUDY-PACKAGE.json"]["n_reported_values"]==60 and
            reports["STUDY-INPUTS.json"]["study_first_order_summary_available"] is False,"P131 sensitivity profiles or direct-input availability changed")
    require(reports["STUDY-PRIVATE-RETENTION.json"]["full_member_sha256_readback"] and reports["STUDY-PRIVATE-RETENTION.json"]["member_count"]==202 and
            len(reports["STUDY-REFERENCES.json"]["objects"])==9 and reports["STUDY-REFERENCES.json"]["LD_chromosomes_verified"]==22,"P131 custody incomplete")
    for name in required:
        if name.startswith("STUDY-") and name.endswith(".json"):
            require(reports[name]["status"].startswith("PASS"),"Missing P131 validation or source custody: "+name)
    rev=reports["REVIEW-COMPARISON.json"];align=reports["REVIEW-ALIGN.json"]["profiles"];fig=reports["REVIEW-PUBLISHED.json"]
    require(rev["status"]=="PASS" and rev["jar_sha256"]==jar and len(rev["profiles"])==10 and rev["total_summary_fields"]==100 and
            rev["identical_replayed_tables"]==30 and rev["prior_quoted_exit_code"]==2 and rev["independent_ldl_rds_printed_gcp_and_p_matched"] and
            rev["released_ldl_overlap"]["source_only"]==9015 and all(v["accepted"]==1028011 for v in align.values()) and len(align)==4 and
            align["cause-quoted"]["negative_sign"]==494512,"Lipid/CAD benchmark intake, alleles, or fitted records incomplete")
    require(fig["original_Table1_rows"]==30 and fig["selected_pairs"]==429 and fig["BH_1pct_reconstructed"]==59 and
            fig["p_values_capped_in_both_comparisons"]==8,"Published method benchmark incomplete")
    require(reports["REVIEW-RETENTION.json"]["full_member_readback"] and len(reports["REVIEW-REFERENCES.json"]["objects"])==5 and
            all(x["full_readback"] for x in reports["REVIEW-REFERENCES.json"]["objects"]),"Independent reference or result custody incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/lcv/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"LCV corpus re-audit differs")
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="lcv"]
    provider,=[x for x in registry if x["id"]=="lcv"]
    require(item["papers"]==["P131"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc,=[q for q in source["passages"] if q["index"]==42]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="lcv"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="lcv" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P131 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],source_locator="P131 ¶42")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==178,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,lcv_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="lcv"]==[x for x in rows if x[key]!="lcv"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="lcv"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("LCV genetic causality proportion",census,DETAIL+" "+OVERVIEW+" "+NOTES["P131"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"LCV",notice))
    label="Published method and comparator tables"
    for path in META[3:7]:
        marker=f"[Command and comparison results](../../{GUIDE})"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,marker+" · ["+label+"](../lcv/REVIEW-PUBLISHED.json)",1).encode()
    for path in META[8:]:
        marker=">Command and study roles</a></aside>"
        require(marker in after[path].decode(),"Guide missing from "+path)
        after[path]=after[path].decode().replace(marker,'>Command and study roles</a> · <a href="https://github.com/robbyjo/OmicsMatic/blob/main/docs/literature/lcv/REVIEW-PUBLISHED.json">'+label+'</a></aside>',1).encode()
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
