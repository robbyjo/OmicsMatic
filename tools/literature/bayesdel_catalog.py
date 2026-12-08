"""Publish the source-reviewed two-paper BayesDel family and regenerate its catalog views."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import seaborn_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "17f0935485e2ac2a640132c0a3707baf502ead5f"
SCIENCE = "a0af56f021a57379d563a20e08efaa75393e0dba"
DIR = "docs/literature/bayesdel/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/bayesdel/README.md", "src/main/java/org/jlinalg/cli/BayesDelCli.java"
NOTICE = "bayesdel-notice"
NATIVE = ["bayesdel "+verb for verb in ("annotate","benchmark","severity-odds","evidence")]
UPSTREAM = ["bayesdel original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P103","P174"]
METHODS = {
    "P103":"Compared precomputed BayesDel scores from dbNSFP 4.7 with other missense predictors across phenotype-severity and de novo variant data.",
    "P174":"Used precomputed BayesDel predictions in the in silico assessment of KDM2A missense variants. Table S5 reports both the addAF and noAF models and their dbNSFP rank and prediction fields."
}
NOTES = {
    "P103":"At 25,472 distinct GRCh37 alleles, the original noAF scores agree with all 24,630 published scores. The original table also has scores for 837 alleles left unscored in the supplement; five alleles lack an original score. The all-case benchmark reproduces published average precision at 2,982 positives. The restricted cohort definition remains unresolved.",
    "P174":"All 11 KDM2A missense alleles were matched across the two published genome builds. The 22 allele-specific UCSC addAF and noAF values agree within single-precision rounding. The dbNSFP ranks and predictions were checked separately. All 11 displayed S2 values use addAF, although the cited Pejaver calibration applies to noAF. Seven of the 11 evidence colors agree using the calibrated model."
}
DETAIL = ("BayesDel supplies allele-specific scores for human missense variants. Native Java retrieves published scores, benchmarks classifiers, "
          "compares severity groups, and applies the published noAF evidence bins or P174 display rules. The original Ensembl VEP plugin adapter runs the upstream score lookup.")
OVERVIEW = ("P103 used dbNSFP 4.7 for comparison with popEVE. "+NOTES["P103"]+" P174 used the predictions to assess 11 KDM2A variants.")
ACTION = ("Match the genome assembly, forward REF/ALT and score model. The addAF model includes maximum allele frequency. "
          "UCSC's GRCh37 alternate-base tracks require a matching indexed FASTA. Keep missing scores separate from zero. P174 displayed addAF values against cutoffs calibrated for noAF. Select noAF for that calibration and label a literal paper replay separately. "
          "SKIP3 identifies missing files or a required runtime. FAIL2 identifies invalid inputs or failed execution. See WARNINGS.md for the affected records and corrective action.")
PRIOR_NOTICE = prior.CURRENT_NOTICE
CURRENT_NOTICE = ("Of the seven newly identified tools, seaborn and BayesDel now have validated operations in the toolbox. Five remain pending: Image Studio/Lite (six papers), "
                  "VEST4 (two papers), and MethylDackel, metilene and MutPred2 (one each).")
NEXT = ("**Next priority is VEST4 score annotation (P103 and P174).** Both studies used precomputed missense predictions. "
        "dbNSFP distributes the academic score tables, and CRAVAT documents the original VEST4 predictions. "
        "Verify transcript-specific scores against the released study tables and distinguish the per-transcript value from any variant-level summary. "
        "Image Studio/Lite occurs in six papers; the current vendor software requires registration and the availability of the historical Lite version differs. "
        "[dbNSFP academic data](https://www.dbnsfp.org/download/) · [CRAVAT VEST4](https://www.cravat.us/CRAVAT/help.jsp) · [Image Studio](https://www.licorbio.com/image-studio-lite)")


def totals():
    old = prior.totals()
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1, missing_labels=old["missing_labels"]-1)


def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    before,after=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java","native"),("{} missing labels","missing_labels")]:
        old=template.format(before[key])
        require(intro.count(old)==1,"Previous handover count differs")
        intro=intro.replace(old,template.format(after[key]))
    intro=intro.replace("seaborn/REGISTRY.json","bayesdel/REGISTRY.json")
    old_next,=[s for s in sections if s.startswith("**Next priority is BayesDel")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 207 ")]
    eta=old_eta
    for old,new in [("remaining 207 named tools","remaining 206 named tools"),("fixed list of 207 in about 3.1","fixed list of 206 in about 3.1"),
                    ("234 to 207, equivalent to 8.1","234 to 206, equivalent to 7.9"),("Of the 207 outstanding","Of the 206 outstanding")]:
        require(eta.count(old)==1,"Unexpected ETA marker: "+old)
        eta=eta.replace(old,new)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s.replace(PRIOR_NOTICE,CURRENT_NOTICE) for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](bayesdel/README.md)",OVERVIEW+" "+NOTES["P174"]+" [Two paper roles](bayesdel/PAPERS.md)",
                        ACTION,NEXT,*queue,eta,*history]).encode()


def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","BUILD.json","ANNOTATION.md","PAPERS.md","SOURCE-ROLES.json","ORIGINAL.md","ORIGINAL-REFERENCES.json",
              "ORIGINAL-P103.json","ORIGINAL-UCSC.json","ANNOTATION-STUDY.json","ANNOTATION-DIAGNOSTICS.json","ANNOTATION-REFERENCES.json",
              "ANNOTATION-RETENTION.json","UPSTREAM-COMPARISON.json","BENCHMARK-COMPARISON.json","ORIGINAL-COMPARISON.json","ORIGINAL-ASSEMBLIES.json","ORIGINAL-RETENTION.json","STUDY-P103-RANK.json","STUDY-P103-ODDS.json","STUDY-P174.json","STUDY-SENSITIVITY.json","STUDY-REFERENCES.json","UPSTREAM-RETENTION.json","UPSTREAM-REFERENCES.json","STUDY-PRIVATE-RETENTION.json","ORIGINAL-VEP.md"}
    require(required.issubset(names),"Missing source evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        local=(ROOT/DIR/name).read_bytes()
        require(raw==local or raw==local.replace(b"\r\n",b"\n"),"Evidence differs from frozen science: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"): reports[name]=json.loads(raw)
    build=reports["BUILD.json"]; jar=build["jar_sha256"]
    for name,r in reports.items():
        if "jar_sha256" in r: require(r["jar_sha256"]==jar,"Artifact mismatch: "+name)
    annotation=reports["ANNOTATION-STUDY.json"]
    require(annotation["released_variants"]==11 and annotation["direct_allele_specific_UCSC_values_exact"]==22 and
            sum(v["scores"] for v in annotation["profiles"].values())==66 and annotation["profiles"]["dbnsfp"]["exact_source_D_T_fields"]==22,"P174 allele comparison")
    require(len(reports["ANNOTATION-DIAGNOSTICS.json"]["cases"])==10 and reports["ANNOTATION-RETENTION.json"]["full_member_sha256_readback"]
            and reports["ANNOTATION-REFERENCES.json"]["complete_generation_readback"],"Allele diagnostic or custody failure")
    require(set(reports["SOURCE-ROLES.json"]["source_roles"])==set(PAPERS),"Two-paper source audit mismatch")
    require(build["tests_passed"]==len(build["tests"])==10 and build["packaged_help"] and build["packaged_entry_sha256"],"Missing package tests or classes")
    for name,report in reports.items():
        if "packaged_jar_sha256" in report: require(report["packaged_jar_sha256"]==jar,"Packaged artifact mismatch: "+name)
    orig=reports["ORIGINAL-COMPARISON.json"]
    require(orig["status"]=="PASS" and len(orig["profiles"])==6 and orig["scientific_values"]==47859 and
            all(p["max_source_precision_error"]==0 for p in orig["profiles"]),"Historical score comparison differs")
    p103=reports["ORIGINAL-P103.json"]
    require(p103["distinct_keys"]==25472 and p103["same_at_1e_12"]==24630 and p103["classification"]["author-only"]==837 and
            p103["classification"]["both-absent"]==5,"P103 source coverage differs")
    require(sum(v["source_to_float32_exact"] for v in reports["ORIGINAL-UCSC.json"]["numerical_comparison"].values())==9615 and
            reports["ORIGINAL-ASSEMBLIES.json"]["validated_alleles"]==3162,"UCSC scores or assembly mapping differ")
    vep=reports["UPSTREAM-COMPARISON.json"]
    require(vep["vep"]=="115.2" and all(vep["profiles"][f]["author_score_cells_identical"]==6071 for f in ["addAF","noAF"]),
            "Original VEP plugin parity differs")
    study=reports["STUDY-P174.json"]
    require(study["variants"]==study["printed_colors_agree_addAF"]==study["matching_addAF_scores_truncated_to_3_decimals"]==11 and
            study["printed_colors_agree_noAF"]==7,"P174 score-model discrepancy differs")
    ranking=reports["STUDY-P103-RANK.json"]
    require(ranking["source_rows"]==26658 and ranking["missing_variant_scores"]==1711 and
            abs(ranking["results"]["all_cases"]["difference_from_published"])<3e-10 and
            ranking["results"]["flagged_variants"]["difference_from_published"]<-.02,"P103 ranking or limited inclusion scope differs")
    require(sum(x["published_P_values_checked"] for x in reports["STUDY-P103-ODDS.json"]["summary"].values())==722 and
            reports["STUDY-SENSITIVITY.json"]["variant_rows_recovered"]==1706,"P103 odds or secondary missing-score analysis differs")
    require(len(reports["ORIGINAL-REFERENCES.json"]["reference_objects"])==3 and
            all(x["full_generation_readback"] for x in reports["ORIGINAL-REFERENCES.json"]["reference_objects"]) and
            reports["ORIGINAL-RETENTION.json"]["complete_readback"],"Original numerical retention or source readback missing")
    benchmarks=reports["BENCHMARK-COMPARISON.json"]
    require(benchmarks["status"]=="PASS" and len(benchmarks["P103_subject_rankings"])==6 and
            benchmarks["total_subject_rank_tie_blocks_checked"]==66835 and benchmarks["P103_severity_odds"]["count_rows"]==40
            and benchmarks["P103_severity_odds"]["published_pairwise_cells"]==722
            and benchmarks["P174_evidence"]["original_pdf_fills_matched"]=={"addAF":11,"noAF":7},"Packaged study benchmark differs")
    require(len(reports["STUDY-REFERENCES.json"]["public_reusable_references"])==3 and
            all(x["complete_generation_readback"] for x in reports["STUDY-REFERENCES.json"]["public_reusable_references"])
            and reports["STUDY-PRIVATE-RETENTION.json"]["files"]==65 and reports["STUDY-PRIVATE-RETENTION.json"]["second_full_readback"],
            "Study evidence did not complete full readback")
    require(all(reports[name]["status"]=="PASS" for name in ("UPSTREAM-REFERENCES.json","UPSTREAM-RETENTION.json",
            "UPSTREAM-COMPARISON.json","ANNOTATION-DIAGNOSTICS.json","ANNOTATION-STUDY.json")),"Incomplete numerical or custody evidence")
    require(len(reports["UPSTREAM-REFERENCES.json"]["references"])==3 and all(x["full_readback"] for x in reports["UPSTREAM-REFERENCES.json"]["references"]) and reports["UPSTREAM-RETENTION.json"]["members"]==7 and
            reports["UPSTREAM-RETENTION.json"]["all_members_reread"],"Incomplete VEP source or result readback")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=build["implementation_commit"],
                jar_sha256=jar,jar_bytes=build["jar_bytes"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)

def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    old_roles=prior.prior.roles.audit(cache)
    require(old_roles==json.loads((ROOT/prior.prior.ADDITIONS).read_bytes()),"New P174 tool baseline corpus evidence differs")
    source_audit=runpy.run_path(str(ROOT/'tools/literature/bayesdel/study_roles.py'))['audit'](cache)
    require(source_audit==json.loads((ROOT/SOURCE).read_bytes()),'BayesDel corpus re-audit differs')
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="bayesdel"]
    provider,=[x for x in registry if x["id"]=="bayesdel"]
    require(item["papers"]==PAPERS and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"]
        source=old_roles["applications"]["bayesdel"][pid]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="bayesdel"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="bayesdel" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==source["primary"]["sha256"],"Source locator changed: "+pid)
        require(entry["evidence_paragraph_sha256"] in {x["sha256"] for x in source_audit["source_roles"][pid]["passages"]},"Primary article passage absent from source audit: "+pid)
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row["source_role_qualification"],record=SOURCE,
                    article_evidence=prior.prior.ADDITIONS,reported_version=source["version"],
                    role=source_audit["source_roles"][pid]["role"],references=source_audit["source_roles"][pid]["references"])
    for row in (item,provider):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();counts=Counter(t["implementation_status"] for t in tools)
    require(sum(t["implementation_status"]=="missing" and len(t["papers"])==1 for t in tools)==192,"Missing singleton census changed")
    summary.update(current_effective_registry=REGISTRY,bayesdel_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="bayesdel"]==[x for x in rows if x[key]!="bayesdel"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="bayesdel"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("BayesDel missense scores and two-paper benchmarks",census,DETAIL+" "+OVERVIEW+" "+NOTES["P174"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"BayesDel",notice))
    for path in [*META[3:7],*META[8:]]:
        require(after[path].count(PRIOR_NOTICE.encode())==1,"Previous BWA-meth role notice changed")
        after[path]=after[path].replace(PRIOR_NOTICE.encode(),CURRENT_NOTICE.encode())
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True);parser.add_argument("--apply",action="store_true")
    args=parser.parse_args();before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
