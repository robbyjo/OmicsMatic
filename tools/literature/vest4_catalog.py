"""Publish the source-reviewed two-paper VEST4 family and regenerate its catalog views."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess

import bayesdel_catalog as prior
import bwameth_catalog as added
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "aefd16426baea73bee6962ce97104afb63a6a52a"
SCIENCE = "c3033cbc7c4e9f48dfa20c8b7c92694a139e6db1"
DIR = "docs/literature/vest4/"
SCOPE, REGISTRY, SOURCE = [DIR+name for name in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
GUIDE, ENTRY = "literature/vest4/README.md", "src/main/java/org/jlinalg/cli/Vest4Cli.java"
NOTICE = "vest4-notice"
NATIVE = ["vest4 "+verb for verb in ("annotate","benchmark","severity-odds","evidence")]
UPSTREAM = ["vest4 original"]
COMMANDS = NATIVE+UPSTREAM
PAPERS = ["P103","P174"]
METHODS = {
    "P103":"Compared dbNSFP 4.7 VEST4 missense scores with popEVE and other predictors across disease severity and de novo observations.",
    "P174":"Retrieved VEST4 scores from dbNSFP for KDM2A missense variants. The supplement identifies the Ensembl transcript and protein for each score."
}
NOTES = {
    "P103":"The published workbook assigns multiple finite scores to 127 distinct alleles. On chromosomes 11 and 19, all 53 distinct reported values for 26 such alleles occur among the original dbNSFP 4.7a transcript scores; only 26 values are allele maxima. The all-case capped average precision reproduces the paper’s 0.923651345.",
    "P174":"The 11 published scores match the selected transcripts across 37 original dbNSFP transcript slots. None of the 11 allele maxima matches the reported score. Substituting the variant-level rankscore preserves the 11 broad color directions but changes six evidence strengths."
}
DETAIL = ("VEST4 retrieves transcript-specific scores for human missense variants. Native Java retains transcript and protein identifiers, records missing slots, "
          "and optionally aggregates matched scores. The toolbox also computes the study benchmarks and published evidence categories. The original OpenCRAVAT adapter runs the VEST module.")
OVERVIEW = ("P103 used dbNSFP 4.7 for predictor comparisons. "+NOTES["P103"]+" P174 reported the raw score for each study transcript. P091 mentioned unversioned VEST as a component of REVEL.")
ACTION = ("Match genome assembly, forward alleles, transcript, protein and amino-acid change. Keep VEST4_score distinct from the variant-level VEST4_rankscore. "
          "Use explicit max or mean aggregation only for the intended question. Missing slots retain their positions. A GRCh38 query with an index on hg19 columns or zero-based coordinates scans the primary columns and issues a warning. The restricted P103 case-group benchmark remains unresolved. "
          "SKIP3 identifies missing inputs or software. FAIL2 identifies an invalid or unsuccessful run. Read WARNINGS.md for corrective action.")
PRIOR_NOTICE = prior.CURRENT_NOTICE
CURRENT_NOTICE = ("Of the seven newly identified tools, seaborn, BayesDel and VEST4 now have validated operations in the toolbox. Four remain pending: "
                  "Image Studio/Lite (six papers), and MethylDackel, metilene and MutPred2 (one each).")
NEXT = ("**Next executable priority is MethylDackel (P174).** The authors used it for cytosine methylation calls and regional methylation rates. "
        "Its original MIT-licensed implementation accepts the indexed human bisulfite alignments already retained during BWA-meth validation. The participant-level P174 alignments are unavailable. "
        "Bionano Solve and Bionano Access each occur in P082 and P225. The vendor provides public optical-mapping examples, while the historical study runtimes and applicable terms still need verification. "
        "Image Studio/Lite occurs in six papers and its current edition requires registration. [MethylDackel](https://github.com/dpryan79/MethylDackel) · "
        "[P174 alignment evidence](bwa-meth/ORIGINAL.md) · [Bionano public data](https://bionano.com/public-datasets/) · [Image Studio](https://www.licorbio.com/image-studio-lite)")


def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)


def handover(previous):
    title,intro,*sections=previous.decode().split("\n\n")
    before,after=prior.totals(),totals()
    for template,key in [("**{} tool families**","scoped_families"),("{} native Java","native"),("{} missing labels","missing_labels")]:
        old=template.format(before[key]);require(intro.count(old)==1,"Previous handover count differs")
        intro=intro.replace(old,template.format(after[key]))
    intro=intro.replace("bayesdel/REGISTRY.json","vest4/REGISTRY.json")
    old_next,=[s for s in sections if s.startswith("**Next priority is VEST4")]
    old_eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 206 ")]
    eta=old_eta
    for old,new in [("remaining 206 named tools","remaining 205 named tools"),("fixed list of 206 in about 3.1","fixed list of 205 in about 3.1"),
                    ("equivalent to 2.0–6.9 weeks","equivalent to 2.0–6.8 weeks"),("234 to 206, equivalent to 7.9","234 to 205, equivalent to 7.7"),
                    ("Of the 206 outstanding","Of the 205 outstanding")]:
        require(eta.count(old)==1,"Unexpected ETA marker: "+old)
        eta=eta.replace(old,new)
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed dated inventory URLs")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    history=[s.replace(PRIOR_NOTICE,CURRENT_NOTICE) for s in sections if s not in [old_next,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](vest4/README.md)",OVERVIEW+" "+NOTES["P174"]+" [Paper and indirect roles](vest4/PAPERS.md)",
                          ACTION,NEXT,*queue,eta,*history]).encode()

def qualify():
    paths=subprocess.check_output(["git","ls-tree","--name-only","-r",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(p[len(DIR):] for p in paths if p.endswith((".md",".tsv",".json")) and "CLEANUP" not in p)
    required={"README.md","BUILD.json","ANNOTATION.md","PAPERS.md","SOURCE-ROLES.json","ORIGINAL.md"}
    required.update("ANNOTATION-"+s+".json" for s in ("COMPARISON","P103","DIAGNOSTICS","REFERENCES","RETENTION"))
    required.update("ORIGINAL-"+s+".json" for s in ("COMPARISON","RUNTIME","SOURCE-COMPARISON","REFERENCES","RETENTION","RELEASE","INSTALL-CHECK"))
    required.update("STUDY-"+s+".json" for s in ("P103-RANK","P103-SEVERITY","P174","RECOVERY-SENSITIVITY","REFERENCES","PRIVATE-RETENTION"))
    required.update({"BENCHMARK-COMPARISON.json","CLINVAR-COMPARISON.json","CLINVAR-REFERENCES.json"})
    require(required.issubset(names),"Missing source evidence: "+str(required.difference(names)))
    hashes,reports={},{}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        local=(ROOT/DIR/name).read_bytes()
        require(raw==local or raw==local.replace(b"\r\n",b"\n"),"Evidence differs from frozen science: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"): reports[name]=json.loads(raw)
    build=reports["BUILD.json"];jar=build["jar_sha256"]
    require(build["tests_passed"]>=22 and build["packaged_entry_sha256"],"Missing tested reference-axis correction")
    replay=reports["ORIGINAL-RELEASE.json"]
    require(replay["release_jar_sha256"]==jar and len(replay["replayed_compared_scientific_tables_sha256"])==8 and
            set(replay["changed_original_resources"])=={"org/jlinalg/cli/Vest4Cli.class"} and
            replay["direct_comparisons"]==reports["ORIGINAL-COMPARISON.json"]["direct_comparisons"],"Original engine release replay differs")
    for name,r in reports.items():
        expected=replay["original_run_jar_sha256"] if name in ("ORIGINAL-COMPARISON.json","ORIGINAL-RETENTION.json") else jar
        if "jar_sha256" in r: require(r["jar_sha256"]==expected,"Artifact mismatch: "+name)
    roles=reports["SOURCE-ROLES.json"]
    require(roles["articles"]==250 and set(roles["source_roles"])==set(PAPERS) and set(roles["indirect_family_mentions"])=={"P091"},"Corpus roles differ")
    profiles=reports["ANNOTATION-COMPARISON.json"]["profiles"]
    for x in ("stream","tabix-max","tabix-mean"):
        r=profiles[x]
        require((r["input_alleles"],r["matched_slots"],r["finite_transcript_scores"],r["missing_slots"])==(363,901,773,128) and
                r["max_aggregate_abs_difference"]<1e-15,"Native historical table differs: "+x)
    for x in ("GRCh37-selected","GRCh38-selected"):
        r=profiles[x]
        require(r["study_alleles"]==r["exact_transcript_protein_and_amino_acid"]==r["ranks_matching_study_at_1e_8"]==11 and r["max_score_difference"]==0,"P174 source selectors differ")
    require(profiles["P174-unfiltered"]=={"alleles":11,"available_slots":37,"maxima_equal_published":0},"P174 transcript maxima differ")
    require(all(profiles[x]["numeric_and_transcript_tables_byte_identical"] and profiles[x]["streaming_fallback_warning"] for x in ("secondary-index","zero-based")),"Missing VEST4 index-axis protection")
    conflicts=reports["ANNOTATION-P103.json"]
    require(tuple(sum(v[k] for v in conflicts["chromosomes"].values()) for k in ("loci","checked_transcript_slots","matching_any_transcript","matching_maximum"))==(26,111,53,26),"P103 allele analysis differs")
    scans=conflicts["direct_full_chromosome_checks"]["chromosomes"]
    require(all(v["all_member_bytes_read_and_crc_checked"] for v in scans.values()) and sum(v["source_records_examined"] for v in scans.values())==10456995,"Original chromosome coverage differs")
    diagnostics=reports["ANNOTATION-DIAGNOSTICS.json"]
    require(len(diagnostics["checked_statuses"])==5 and diagnostics["missing_score_file"]==3 and diagnostics["malformed_vector"]==2 and diagnostics["existing_result_byte_preserved"],"Missing diagnostic protection")
    original=reports["ORIGINAL-COMPARISON.json"];versions=reports["ORIGINAL-RUNTIME.json"]
    require((versions["framework"],versions["vest_module"],versions["vest_data_release"])==("OpenCRAVAT 3.2.4","4.5.2","4.0.0"),"Original versions differ")
    require(original["status"]=="PASS" and len(original["direct_comparisons"])==4 and len(original["controls"])>=5,"Original runtime failure")
    older=reports["ORIGINAL-SOURCE-COMPARISON.json"]["dbNSFP4.7a"]
    require((older["compared_variant_maxima"],older["equal_variant_maxima"],older["dbNSFP_transcript_scores"],older["same_transcript_score"])==(363,252,773,581),"Cross-release scientific discrepancy changed")
    ranking=reports["STUDY-P103-RANK.json"];paper=reports["STUDY-P174.json"]
    require(ranking["observations"]==26658 and ranking["distinct_alleles"]==25472 and ranking["distinct_alleles_with_multiple_nonmissing_scores"]==127 and
            abs(ranking["profiles"]["all_cases"]["paper_cap_difference"])<2e-10,"P103 recovered ranking differs")
    require((paper["printed_value_matches_raw"],paper["printed_value_matches_rankscore"],paper["rows_with_different_strength_if_rankscore_is_used"])==(11,0,6),"P174 evidence discrepancy differs")
    bench=reports["BENCHMARK-COMPARISON.json"]
    require(bench["status"]=="PASS" and len(bench["subject_rankings"])==6 and bench["total_score_tie_blocks_checked"]==5917 and bench["VEST4_severity"]["published_pairwise_cells"]==74 and
            bench["P174_evidence"]["directions_equal_PDF_fill"]==11,"Study package comparisons differ")
    clinical=reports["CLINVAR-COMPARISON.json"]["group_metrics"]["all"]
    require(clinical["positives"]==2350 and clinical["negatives"]==660 and clinical["max_abs_error"]<1e-15,"Independent ClinVar comparison differs")
    require(all(reports[stem+"-REFERENCES.json"]["full_generation_readback"] for stem in ("ANNOTATION","ORIGINAL")) and
            all(x["complete_generation_readback"] for x in reports["STUDY-REFERENCES.json"]["public_reusable_references"]) and
            all(x["full_readback"] for x in reports["CLINVAR-REFERENCES.json"]["records"]),"Source reference readback incomplete")
    require(reports["ORIGINAL-RETENTION.json"]["every_member_fully_reread"] and reports["ANNOTATION-RETENTION.json"]["full_member_sha256_readback"] and
            reports["STUDY-PRIVATE-RETENTION.json"]["second_full_readback"],"Private scientific data retention incomplete")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,source_commit=build["implementation_commit"],
                jar_sha256=jar,jar_bytes=build["jar_bytes"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    old_roles=added.roles.audit(cache)
    require(old_roles==json.loads((ROOT/added.ADDITIONS).read_bytes()),"New P174 tool baseline corpus evidence differs")
    source_audit=runpy.run_path(str(ROOT/'tools/literature/vest4/study_roles.py'))['audit'](cache)
    require(source_audit==json.loads((ROOT/SOURCE).read_bytes()),'VEST4 corpus re-audit differs')
    record=qualify()
    status="native-subset-validated"
    item,=[x for x in tools if x["id"]=="vest4"]
    provider,=[x for x in registry if x["id"]=="vest4"]
    require(item["papers"]==PAPERS and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected baseline coverage")
    for paper in [p for p in papers if p["paper_id"] in PAPERS]:
        pid=paper["paper_id"]
        source=old_roles["applications"]["vest4"][pid]
        entry,=[r for r in paper["tools"] if r["tool_id"]=="vest4"]
        review,=[r for r in ledger["reviews"] if r["tool_id"]=="vest4" and r["pmcid"]==paper["pmcid"]]
        require(entry["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==source["primary"]["sha256"],"Source locator changed: "+pid)
        require(entry["evidence_paragraph_sha256"] in {x["sha256"] for x in source_audit["source_roles"][pid]["passages"]},"Primary article passage absent from source audit: "+pid)
        for row in (entry,review):
            row.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid])
            row["source_role_qualification"]=dict(row["source_role_qualification"],record=SOURCE,
                    article_evidence=added.ADDITIONS,reported_version=source["version"],
                    role=source_audit["source_roles"][pid]["role"],references=source_audit["source_roles"][pid]["original_method_citations"])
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
    summary.update(current_effective_registry=REGISTRY,vest4_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"Post-transition census mismatch")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path]);old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key]!="vest4"]==[x for x in rows if x[key]!="vest4"],"Unrelated record changed: "+path)
    def other(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="vest4"]) for p in rows]
    require(other(papers)==other(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=PAPERS,
                  new_observations=0,implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                  qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("VEST4 transcript scores and two-paper benchmarks",census,DETAIL+" "+OVERVIEW+" "+NOTES["P174"],ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"VEST4",notice))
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
