"""Publish the qualified direct-source human DoRothEA annotation in the fixed paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000,sys.getrecursionlimit()))
import snptest_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
raw_git,sha,encode,frozen=prior.raw_git,prior.sha,prior.encode,prior.frozen
BASE="636a403cd3c8fe5e7d5187c905983112826f2c4a"
PACKAGE="5998c776fd459dd38df4de2cf9f5cd07e9f7fb7d"
STUDY="f22f1621081d4dbac4b4d11d9542230af3978383"
JAR="53bfde0a11a8ca9433e52be82f2d37dfb41586d8b6e913a806d8fe6b641c4641"
TOOL="dorothea"
DIR,SCRIPTS="docs/literature/dorothea/","tools/literature/dorothea/"
GUIDE="literature/dorothea/NATIVE.md"
REGISTRY,SCOPE,SOURCE=(DIR+n for n in ("REGISTRY.json","CATALOG-SCOPE.json","SOURCE-ROLES.json"))
NOTICE="dorothea-notice"
ENTRY="src/main/java/org/jlinalg/cli/DorotheaCli.java"
IDS=["P169"]
NATIVE=["dorothea annotate"]
UPSTREAM=[]
COMMANDS=NATIVE
STATUS="native-subset-validated"
SOURCE_SHA="23eafa4ba6db3f74dc7d7546cea631ce8377f3f22ede4e3be2431aacd14d8da9"
DETAIL=("Native Java imports human-global and pan-cancer DoRothEA regulon TSVs, selects cumulative confidence "
        "grades A–E and annotates exact query symbols at the TF or target endpoint. It preserves direction, "
        "signed mode, source order and repeated records and reports per-gene coverage.")
ACTION=("Obtain the full signed human resource under its academic-use terms and declare its tissue context. Check symbols and the confidence "
        "threshold when genes are absent or below threshold. For P169’s historical combined oncoEnrichR reports, use "
        "omnipath tf-target and the archived collection. Missing source files give SKIP3. Correct unsupported grades, "
        "missing modes, or a mismatched known collection for FAIL2 and rerun in a new directory.")
NOTES={"P169":"P169 annotated colorectal-cancer GWAS genes using prior DoRothEA/OmniPath TF-target evidence "
       "through oncoEnrichR 1.4.2.1. The study reports neither a DoRothEA version nor a confidence cutoff. D is the "
       "verified wrapper default. Its publication describes observational annotation and separately reports motif enrichment."}
RESULTS=("All 667,734 records from the two official R objects matched in source order; independent R also matched "
         "the annotation, query-coverage and confidence tables at every cutoff in both collections. All 213,230 "
         "pan-cancer study pairs matched the raw resource in confidence and sign. The unsigned historical global "
         "table shared 27,596 directed pairs with the signed global R table.")


def totals():
    old=prior.totals()
    return dict(old, scoped_families=old["scoped_families"]+1,native=old["native"]+1,
                missing_labels=old["missing_labels"]-1)


def handover(previous):
    blocks=previous.decode().split("\n\n")
    for old,new in (("**398 tool families**","**399 tool families**"),("149 native","150 native"),
                    ("176 missing labels","175 missing labels"),("snptest/REGISTRY.json","dorothea/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Previous handover census differs")
        blocks[1]=blocks[1].replace(old,new)
    idx,=[i for i,b in enumerate(blocks) if b.startswith("**Next human cancer methods priority is DoRothEA in P169.**")]
    blocked=blocks.pop(idx).split("MaxQuant (six papers)",1)[1]
    queue=("**Next human genetics priority is ped-sim in P078.** The ancient human identity-by-descent study used "
           "100 pedigree simulations per relationship class. Verify the pedigree, reference haplotypes, recombination "
           "model and segment comparison using the existing public IBD evidence. MaxQuant (six papers)"+blocked)
    idx,=[i for i,b in enumerate(blocks) if b.startswith("**Estimated time for the remaining 176")]
    blocks[idx]=blocks[idx].replace("176","175").replace("164 occur in one paper","163 occur in one paper").replace("1.7–5.9 weeks","1.7–5.8 weeks")
    additions=[DETAIL+" [Commands](dorothea/NATIVE.md)",RESULTS+" [Study evidence](dorothea/PAPERS.md)",ACTION,queue]
    return "\n\n".join(blocks[:2]+additions+blocks[2:]).encode()


def qualify_package():
    raw=frozen(PACKAGE,DIR+"BUILD.json")
    build=json.loads(raw)
    require(build["status"]=="PASS" and build["jar_sha256"]==JAR and build["java_release"]==17
            and not build["hosted_actions_used"] and build["public_commands"]==COMMANDS
            and build["focused_tests"]=={"org.jlinalg.cli.DorotheaCliTest":6,"org.jlinalg.cli.OmniPathTfTargetsTest":3}
            and len(build["packaged_entry_checks"])==14 and not build["canonical_reference_data_bundled"],"Native package differs")
    for name,digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE,name).replace(b"\r\n",b"\n"))==digest,"Tested source differs: "+name)
    return dict(evidence_commit=PACKAGE,evidence_sha256={"BUILD.json":sha(raw)},package_sha256=JAR,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def qualify_study():
    evidence={}
    def report(name):
        raw=frozen(STUDY,DIR+name)
        evidence[name]=sha(raw)
        return json.loads(raw) if name.endswith(".json") else raw
    for name in ("NATIVE.md","PAPERS.md","CONFIDENCE-SENSITIVITY.md","P169-FIGURE-ARROWS.tsv"):
        report(name)
    roles=report("SOURCE-ROLES.json")
    p=roles["papers"]["P169"]
    require(roles["screened"]==250 and roles["direct"]==IDS and set(roles["full_text_candidates"])=={"P025","P169"}
            and "Author given name" in roles["excluded_name_matches"]["P025"] and p["primary"]["sha256"]==SOURCE_SHA
            and p["paper_named_DoRothEA_version"] is None and p["paper_named_confidence_cutoff"] is None
            and p["verified_wrapper_default_minimum_confidence"]=="D" and not p["TF_activity_estimation_reported"],
            "P169 resource role or attribution differs")
    refs=report("P169-REFERENCE-CHECK.json")
    require(refs["status"]=="PASS" and len(refs["files"])==4,"P169 source reference checks differ")
    cross=report("P169-CROSSWALK.json")
    tumor=cross["collections"]["pancancer"];global_set=cross["collections"]["global"]
    require(cross["status"]=="PASS" and tumor["shared_ordered_pairs"]==tumor["shared_pairs_equal_grade"]==tumor["shared_modes_agree"]==213230
            and tumor["all_keys_match_in_source_order"] and tumor["visible_arrows"]["published_signs_agree_with_package"]==15
            and global_set["historical_rows"]==276731 and global_set["shared_ordered_pairs"]==27596
            and global_set["shared_pairs_with_historical_mode"]==0 and global_set["visible_arrows"]["official_pair_present_at_D"]==6,
            "Historical DoRothEA and combined oncoEnrichR source comparison differs")
    sensitivity=report("CONFIDENCE-SENSITIVITY.json")
    require(sensitivity["raw_symbols"]==208 and sensitivity["resolved_symbols"]==205 and
            all(set(c["cumulative_cutoffs"])==set("ABCDE") for c in sensitivity["contexts"].values()),"P169 confidence sensitivity differs")
    full=report("FULL-IMPORT.json")
    require(full["status"]=="PASS" and full["jar_sha256"]==JAR and full["confidence_cutoff"]=="E" and full["query"] is None,
            "Full-package comparison differs")
    for name,n in (("global",454504),("pancancer",213230)):
        c=full["comparisons"][name]
        require(c["ordered_exact_records"]==c["all_overlap_labels_verified"]==n and c["ordered_source_field_values"]==4*n
                and c["grade_sign_scope_counts_verified"]==30,"Full ordered source reference differs: "+name)
    report("REFERENCES.md")
    source=report("REFERENCES.json")
    require(source["version"]=="1.16.0" and source["commit"]=="2ec02fd85a92889706e8aba38a6d7c28f10aeac5"
            and len(source["objects"])==7 and all(o["full_readback_verified"] and int(o["generation"])>0 and
            len(o["sha256"])==64 and o["bytes"]>0 for o in source["objects"]),"Public-source recovery records differ")
    control=report("REFERENCES-QUALIFICATION.json")
    require(control["jar_sha256"]==JAR and control["unique_resolved_genes"]==205 and control["compared_files"]==30
            and control["ordered_normalized_tables_identical"] and {(c["collection"],c["min_confidence"]) for c in control["comparisons"]}
            =={(t,g) for t in ("human-global","human-pancancer") for g in "ABCDE"}
            and control["wrong_canonical_collection"]=={"exit":2,"annotations_emitted":False,"recovery_names_correct_collection":True},
            "Ten all-field original R comparisons or wrong collection control differs")
    return dict(evidence_commit=STUDY,evidence_sha256=evidence,package_sha256=JAR,
                paper_role_commit="6ba9217def1a4527de5d44ad2a76bed74b5c4d15",study_confidence_commit="6b5ce61e3775cd4684a8c02012747d729ebfdc71"),roles


def transition(cache):
    before = {p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Starting catalog census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=qualify_package()
    record["study_evidence"], roles=qualify_study()
    audit=runpy.run_path(str(ROOT/SCRIPTS/"study_roles.py"))["screen"]
    require(audit(cache)==roles,"Whole-cohort source audit differs")
    paper, = [p for p in papers if p["paper_id"]=="P169"]
    item, = [t for t in tools if t["id"]==TOOL]
    provider, = [t for t in registry if t["id"]==TOOL]
    require(item["papers"]==IDS and item["implementation_status"]==provider["current_coverage"]=="missing",
            "Prior DoRothEA attribution or coverage differs")
    use, = [r for r in paper["tools"] if r["tool_id"]==TOOL]
    review, = [r for r in ledger["reviews"] if r["tool_id"]==TOOL and r["pmcid"]==paper["pmcid"]]
    passage=roles["papers"]["P169"]["primary"]
    require(use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==passage["sha256"]==SOURCE_SHA
            and use["evidence_paragraph_index"]==passage["index"]==51,"Reviewed P169 methods passage differs")
    for row in (use,review):
        row.update(implementation_scope_note=NOTES["P169"],source_role_qualification=dict(
            record=SOURCE,reported_version=None,software="DoRothEA",source_role=NOTES["P169"]))
    methods={"P169":{"use_summary":use["use_summary"],"primary":dict(passage,paragraph_index=passage["index"])}}
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                validation_note=ACTION,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,
                current_qualification=SCOPE,public_CLI_available=True,project_adapter_available=True,
                global_CLI_dispatch_available=True,current_documentation="docs/"+GUIDE,
                source_role_qualification=SOURCE,paper_role_coverage=NOTES,new_scoped_integration_credit=1,
                original_reference_check="official signed human R objects; both sources and all five cutoffs",new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    frequencies=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(frequencies=={1:163,2:6,3:3,4:1,5:1,6:1},"Missing-tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY,dorothea_scope=SCOPE,implementation_status_counts=dict(counts))
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],
                                               including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,
            "Updated census differs")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path])
        rows_before=old["reviews"] if path==META[7] else old
        require([r for r in rows if r[key]!=TOOL]==[r for r in rows_before if r[key]!=TOOL],"Unrelated catalog row changed")
    def unrelated(rows):
        return [dict(p,tools=[t for t in p["tools"] if t["tool_id"]!=TOOL]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper evidence changed")
    record.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=IDS,
                  new_observations=0,missing_labels_by_paper_count=frequencies,implementation_scope=DETAIL,
                  original_reference_check="official signed human R objects; both sources and all five cutoffs",existing_historical_report_command="omnipath tf-target",
                  required_actions=ACTION,paper_notes=NOTES,covered_families=[TOOL],qualified_family_credit=1,
                  new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(v) for p,v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("DoRothEA annotation of colorectal-cancer risk genes",census,DETAIL+" "+RESULTS,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,methods)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
