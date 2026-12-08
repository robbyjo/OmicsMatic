"""Qualify RE2C correlated fixed-effect meta-analysis and its original R companion."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import expansionhunter_denovo_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "0889db14e4b73cf07eac09cb128196625566e25b"
SCIENCE = "378d83f0988b4ccafbbf25cb279e0fd47cebef2d"
DIR = "docs/literature/re2c/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/re2c/README.md", "src/main/java/org/jlinalg/cli/Re2cCli.java"
NOTICE = "re2c-notice"
NATIVE = ["re2c lin-sullivan","re2c overlap-correlation"]
UPSTREAM = ["re2c original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P123"]
METHODS = {"P123":"Used the Lin–Sullivan fixed-effect method in RE2C v1.0.6 to combine multiple sclerosis GWAS associations from two European studies with overlapping samples."}
NOTES = {"P123":"The public study tables yielded 311 matching lead-table entries, including repeated variants and all 11 reported heterogeneity calls. The Japanese nominal count is 25 in Table S7 and 24 in the manuscript. An exact rerun of the European meta-analysis requires the unavailable full original discovery inputs and the authors’ estimated error correlation. P243 cites Lin–Sullivan in a MAOS analysis and does not document RE2C execution."}
DETAIL = ("RE2C combines allele-aligned GWAS estimates using their sampling-error correlation. Native Java implements the Lin–Sullivan fixed-effect analysis used by P123 with RE2C v1.0.6 and constructs correlation matrices from overlapping case/control counts. The companion original R v1.06 implementation also provides the calibrated heterogeneous-effect test.")
OVERVIEW = ("In two independently recovered disease GWAS panels, all 528 native numerical fields agreed with independent covariance solves and 627 source fields agreed exactly with direct RE2C. The Alzheimer’s/Parkinson’s studies shared 5,571 controls. Accounting for overlap reduced the fixed-effect significance count from three to two at P < 2.5 × 10⁻⁸. All eight rheumatoid arthritis/type 1 diabetes decisions agreed with published participant-level results, with the largest common odds-ratio difference of 0.0552.")
ACTION = ("Align effect alleles, assemblies and effect scales first. Supply sampling-error correlation in the same study order as the effects. Genetic correlation is a different parameter. Omitted correlation assumes independence. For case/control overlap, verify counts and that shared participants have consistent case/control status. Use paired NA values for a missing study. Native output reports variance and standard error separately. Original LSse contains variance rounded to two decimals and can be zero. Distinguish the original calibrated RE2C P value from its intermediate unadjusted value and the fixed-effect test. Check excluded.tsv for variants with fewer than two observed studies. SKIP3 identifies an unavailable prerequisite. FAIL2 identifies invalid input or runtime failure.")
NEXT = ("**Next executable priority is REViewer 0.2.7 (P179).** The SCA4 authors used the tagged program to examine an expansion in ZFHX3. Its public source accepts the ExpansionHunter graph-alignment BAM, genotype VCF, variant catalog and matching reference. Verified public HG002 and ZFHX3 control inputs are already available. "
        "Bionano lists current Access and Solve installers, while the historical installations for P082 and P225 still need verification. Illumina’s standalone BCL Convert license limits input to a sequencing instrument owned and operated by the licensee. "
        "[P179](https://doi.org/10.1016/j.ajhg.2023.11.008) · [REViewer source](https://github.com/Illumina/REViewer) · [Bionano downloads](https://bionano.com/software-downloads/) · [Illumina BCL Convert terms](https://support.illumina.com/sequencing/sequencing_software/bcl-convert/downloads.html)")

def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)

def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    old,n=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java families","native"),("{} missing labels","missing_labels")]:
        was=template.format(old[key]); require(intro.count(was)==1,"Unrecognized previous handover census")
        intro=intro.replace(was,template.format(n[key]))
    intro=intro.replace("expansionhunter-denovo/REGISTRY.json","re2c/REGISTRY.json")
    headline=["**367 tool families**","127 native Java families","240 upstream integrations","198 missing labels","3,010 cataloged paper–tool observations","[Effective registry](re2c/REGISTRY.json)"]
    require(all(intro.count(marker)==1 for marker in headline),"Handover census and effective registry differ")
    old_next,=[s for s in sections if s.startswith("**Next executable priority is RE2C")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 199 ")]
    eta=old_eta
    for a,b in [("remaining 199 named tools","remaining 198 named tools"),("fixed list of 199 in about 3.0","fixed list of 198 in about 3.0"),
                ("Of the 199 outstanding labels on December 8, 186","Of the 198 outstanding labels on December 8, 185")]:
        require(eta.count(a)==1,"Unexpected dated ETA marker: "+a);eta=eta.replace(a,b)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands and assumptions](re2c/README.md) · [Original R output](re2c/ORIGINAL.md)",OVERVIEW+" "+NOTES["P123"]+" [Study evidence](re2c/PAPERS.md) · [Independent comparison](re2c/REVIEW.md)",
                         ACTION,NEXT,*queue,eta,*history]).encode()

def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","PAPERS.md","ORIGINAL.md","REVIEW.md","BUILD.json","SOURCE-ROLES.json",
              "NATIVE-COMPARISON.json","ORIGINAL-COMPARISON.json","ORIGINAL-INPUTS.json","ORIGINAL-DIAGNOSTICS.json",
              "STUDY-PACKAGE.json","STUDY-PUBLISHED.json","STUDY-SOURCES.json","STUDY-REFERENCES.json","STUDY-PRIVATE-RETENTION.json","ORIGINAL-REFERENCES.json","ORIGINAL-RETENTION.json","REVIEW-REFERENCES.json","REVIEW-RETENTION.json","REVIEW-DIRECT.json","REVIEW-PACKAGE.json"}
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
    roles=reports["SOURCE-ROLES.json"]; role=roles["source_roles"]["P123"]
    require(roles["status"]=="PASS" and roles["articles"]==250 and set(roles["source_roles"])=={"P123","P243"} and
            [x["index"] for x in role["passages"]]==[38] and role["method_references"]==["CR69","CR70"] and
            not roles["source_roles"]["P243"]["passages"], "Study implementation and indirect citation audit differ")
    comp=reports["REVIEW-PACKAGE.json"]; direct=reports["REVIEW-DIRECT.json"]
    require(comp["status"]=="PASS" and comp["jar_sha256"]==jar and len(comp["settings"])==4 and
            (comp["numeric_cells_compared"],comp["original_result_cells_compared"])==(528,627) and
            direct["status"]=="PASS_WITH_PUBLISHED_ROUNDING_AND_MODEL_DIFFERENCES" and
            [direct[k]["shared_controls"] for k in ("neuro","wtccc")]==[5571,2938] and
            [direct[k]["rows"] for k in ("neuro","wtccc")]==[25,8] and
            direct["wtccc"]["profiles"]["correlated"]["individual_robust"]["pvalue"]["threshold_decisions"]["5e-08"]==8 and
            reports["REVIEW-RETENTION.json"]["scientific_files"]==48 and reports["REVIEW-RETENTION.json"]["all_members_fully_reread"] and
            len(reports["REVIEW-REFERENCES.json"]["references"])==1 and reports["REVIEW-REFERENCES.json"]["references"][0]["complete_readback"],
            "Published case/control cohorts or custody differ")
    native=reports["NATIVE-COMPARISON.json"]; original=reports["ORIGINAL-COMPARISON.json"]; diag=reports["ORIGINAL-DIAGNOSTICS.json"]
    require(native["status"]==original["status"]==diag["status"]=="PASS" and
            native["jar_sha256"]==original["jar_sha256"]==diag["jar_sha256"]==jar and native["variants"]==1920 and
            (original["runs"],original["reported_rows"],original["identical_numerical_fields"])==(9,1845,16863) and diag["count"]>=23,
            "Original or independent numerical qualification differs")
    study=reports["STUDY-PACKAGE.json"]
    require(study["jar_sha256"]==jar and study["status"]=="PASS" and len(study["analyses"])==9 and
            study["total_profile_rows"]==233 and study["total_original_adapter_fields"]==2676,
            "P123 package comparison missing")
    tables=reports["STUDY-PUBLISHED.json"]["workbook_tables"]
    controls=tables["7"]
    require(sum(tables[k]["rows"] for k in ("2","3","4"))==311 and
            (controls["source_nominal_JPN"],controls["paper_prose_nominal_JPN"],controls["nominal_JPN_and_direction_concordant"])==(25,24,25) and
            controls["Q_call_agreement"]==125 and controls["derived_nominal_Q"]==11,
            "Paper lead tables or nominal and heterogeneity counts changed")
    refs=reports["STUDY-REFERENCES.json"]["objects"]
    require(len(refs)==11 and all(x["complete_generation_readback"] for x in refs) and
            all(x["fully_reread"] for x in reports["ORIGINAL-REFERENCES.json"]["references"]) and
            reports["ORIGINAL-RETENTION.json"]["members"]==60 and reports["STUDY-PRIVATE-RETENTION.json"]["files"]==177 and reports["STUDY-PRIVATE-RETENTION.json"]["all_members_verified_by_complete_readback"],
            "Public reference generations or private material missing")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=code,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)

def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    scan=runpy.run_path(str(ROOT/"tools/literature/re2c/study_roles.py"))["scan"](cache)
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"RE2C corpus re-audit differs")
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="re2c"]
    provider,=[x for x in registry if x["id"]=="re2c"]
    require(item["papers"]==["P123"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"];source=scan["source_roles"][pid];loc=source["passages"][0]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="re2c"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="re2c" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"],"P123 source locator changed")
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,role=METHODS[pid],
                references=source["method_references"],reported_version="1.0.6",comparison_version="1.06")
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,papers=PAPERS,paper_count=len(PAPERS),
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==185,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,re2c_scope=SCOPE,implementation_status_counts=dict(counts),
                   reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="re2c"]==[x for x in rows if x[key]!="re2c"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="re2c"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,newly_reviewed_paper_uses=[],implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("RE2C correlated GWAS meta-analysis",census,DETAIL+" "+OVERVIEW+" "+NOTES["P123"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"RE2C",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
