"""Admit the bounded diploid case/control SNPTEST method to the fixed paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import runpy
import sys

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import aracne_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode, frozen = prior.raw_git, prior.sha, prior.encode, prior.frozen
BASE = "11caa9dcd07dd355d5d5fed1899d362f6e231fbf"
PACKAGE = "337c0a2480e156f9cd50eb3ed92e3f0a21d29fa3"
STUDY = "337c0a2480e156f9cd50eb3ed92e3f0a21d29fa3"
JAR = "277d2304a0502a6f2bfe0612fb9822f74ac0bce8dd2d55935eb1e111474dc6f6"
TOOL = "snptest"
DIR, SCRIPTS = "docs/literature/snptest/", "tools/literature/snptest/"
GUIDE = "literature/snptest/NATIVE.md"
REGISTRY, SCOPE, SOURCE = (DIR + name for name in ("REGISTRY.json","CATALOG-SCOPE.json","SOURCE-ROLES.json"))
NOTICE = "snptest-notice"
ENTRY = "src/main/java/org/jlinalg/cli/SnptestCli.java"
IDS = ["P107"]
NATIVE = ["snptest newml"]
UPSTREAM = ["snptest " + k + "-original" for k in ("newml","expected","score","ml")]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
SOURCE_SHA = "dc1102ad35f2da38a801edc691848aafa0aac3cadf4d342f4ca1c6a3e54bbe6a"
DETAIL = ("Native Java fits additive case/control association using all three genotype probabilities and the observed "
          "likelihood. It reports per-B-allele effects, standard errors and likelihood-ratio tests for the common "
          "effect, a binary-carrier interaction and the joint model, with per-variant complete-case and rank checks.")
ACTION = ("Check genotype and phenotype coding, allele order, exclusions and carrier counts in sample-qc.tsv. "
          "A nonregular null score, separation or rank deficiency can leave genetic estimates unavailable. Read "
          "WARNINGS.md and preserve NA rows. The original Oxford launcher requires a user-supplied authorized "
          "SNPTEST 2.5.6 installation. Original execution remains skipped pending license acceptance. Restore absent inputs or runtime for SKIP3 and correct malformed inputs for FAIL2.")
NOTES = {"P107":"SNPTEST 2.5.6 used newml genotype probabilities in EADI and Bonn and in selected EADB-TOPMed "
         "strata. EADB-TOPMed used PLINK2 for APOE2 strata and SNPTEST for the APOE4 carrier interaction. Its "
         "deposited command requests age, sex, genotyping center and 20 PCs. Other cohorts have separate engines and covariates."}
RESULTS = ("Java agreed with independent R fits on 128 observed human variants in 503 public 1000 Genomes samples "
           "using a synthetic outcome. Direct probability-mixture optimization checked additive and interaction "
           "terms on 955 complete simulated samples. All 60 published lead-stratum associations were matched in "
           "the public summary comparison. Individual-level Alzheimer cohort replay remains unavailable.")


def totals():
    old = prior.totals()
    return dict(old, scoped_families=old["scoped_families"]+1, native=old["native"]+1,
                missing_labels=old["missing_labels"]-1)


def handover(previous):
    blocks = previous.decode().split("\n\n")
    for old,new in (("**397 tool families**","**398 tool families**"),("148 native","149 native"),
                    ("177 missing labels","176 missing labels"),("aracne/REGISTRY.json","snptest/REGISTRY.json")):
        require(blocks[1].count(old)==1,"Previous handover census differs")
        blocks[1] = blocks[1].replace(old,new)
    idx, = [i for i,b in enumerate(blocks) if b.startswith("**Next human genetics priority is SNPTEST in P107.**")]
    blocked = blocks.pop(idx).split("MaxQuant (six papers)",1)[1]
    queue = ("**Next human cancer methods priority is DoRothEA in P169.** Verify which graded transcription-factor "
             "targets oncoEnrichR used, distinguish the underlying collection from OmniPath, and compare the source "
             "edges and confidence grades with the published human regulons. MaxQuant (six papers)" + blocked)
    idx, = [i for i,b in enumerate(blocks) if b.startswith("**Estimated time for the remaining 177")]
    blocks[idx]=blocks[idx].replace("177","176").replace("165 occur in one paper","164 occur in one paper").replace("6.7 weeks","6.6 weeks")
    updates = [DETAIL+" [Commands](snptest/NATIVE.md)", RESULTS+" [Study evidence](snptest/PAPERS.md)",ACTION,queue]
    return "\n\n".join(blocks[:2]+updates+blocks[2:]).encode()


def qualify_package():
    raw = frozen(PACKAGE,DIR+"BUILD.json")
    build = json.loads(raw)
    require(build["status"]=="PASS" and build["java_release"]==17 and not build["hosted_actions_used"]
            and build["jar_sha256"]==JAR and build["public_commands"]==COMMANDS and not build["original_binary_bundled"]
            and build["focused_tests"]=={"org.jlinalg.cli.SnptestNativeTest":8,"org.jlinalg.cli.SnptestOriginalTest":5}
            and build["packaged_entry_checks"]["nonregular-mixture"]==0 and build["packaged_entry_checks"]["union-exclusions"]==0,
            "Tested SNPTEST package differs")
    for name,digest in build["source_sha256_lf"].items():
        require(sha(raw_git(PACKAGE,name).replace(b"\r\n",b"\n"))==digest,"Tested source differs: "+name)
    return dict(evidence_commit=PACKAGE,evidence_sha256={"BUILD.json":sha(raw)},package_sha256=JAR,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def qualify_study():
    evidence = {}
    def report(name):
        raw = frozen(STUDY, DIR+name)
        evidence[name] = sha(raw)
        return json.loads(raw) if name.endswith(".json") else raw
    for name in ("NATIVE.md","ORIGINAL.md","PAPERS.md","STUDY-ANALYSIS.md","PUBLIC-SUMMARIES.md","PROBABILITY.md"):
        report(name)
    roles = report("SOURCE-ROLES.json")
    require(roles["screened"]==250 and roles["direct"]==list(roles["full_text_candidates"])==IDS
            and roles["papers"]["P107"]["primary"]["sha256"]==SOURCE_SHA
            and roles["papers"]["P107"]["version"]=="2.5.6","P107 whole-corpus software role differs")
    cohort = report("STUDY-COHORTS.json")
    engines = cohort["cohort_roles"]
    require(all(engines[t]["gwas"]=="SNPTEST 2.5.6" for t in ("EADI","Bonn"))
            and engines["EADB-TOPMed"]["carrier_interaction"]=="SNPTEST 2.5.6"
            and "PLINK2 for APOE2" in cohort["table2_footnotes"]["18"],"Cohort-specific engine assignments differ")
    commands=cohort["author_examples"]["3_INTERACTION_GWAS_ANALYSIS"]["snptest_commands"]
    require(any(c[c.index("-method")+1]=="newml" and c[c.index("-genotype_field")+1]=="GP" and
                c[c.index("-interaction")+1]=="e4_interact" for c in commands),"Author interaction call differs")
    refs = report("STUDY-REFERENCES.json")["objects"]+[report("SUMMARY-REFERENCES.json")]
    require(len(refs)==4 and all(o["full_generation_readback"] and int(o["generation"])>0 and
            o["bytes"]>0 and len(o["sha256"])==64 for o in refs),"Verified public references differ")
    figures=report("STUDY-FORESTS.json")
    require(figures["paired_age_sensitivity_rows"]==16 and figures["max_pooled_vs_printed_marker_pixels"]<0.5,
            "Forest plot comparison differs")
    published=report("SUMMARY-COMPARISON.json")["association_table"]
    require(published["matched"]==published["expected"]==published["same_genomewide_decision"]==60 and
            published["reversed_rows"]==42 and not published["missing"],"Published lead-stratum comparisons differ")
    human=report("HUMAN-NATIVE.json")
    require(human["omicsmatic_jar_sha256"]==JAR and human["within_tolerance_1e-4"] and
            human["source_panel"]["samples"]==503 and human["source_panel"]["synthetic_cases"]==189 and
            all(human["comparisons"][k]["variants"]==128 for k in ("additive","hierarchical")),
            "Public human genotype comparison differs")
    probability=report("PROBABILITY-COMPARISON.json")
    require(probability["status"]=="PASS" and probability["package_sha256"]==JAR and probability["complete_samples"]==955
            and probability["cases"]==399 and probability["controls"]==556 and bool(probability["equal_dosage_check"]),
            "Independent observed-likelihood comparison differs")
    rank=probability["null_rank_regression"]
    require(probability["comparison"]["additive"]["comparisons"]==24 and probability["comparison"]["interaction"]["comparisons"]==40
            and rank["singular_status"]=="ADDITIVE_NONREGULAR_NULL_DOSAGE_RANK" and rank["singular_beta"]==rank["singular_p"]=="NA"
            and rank["included_per_split_allele"]=={"C":200,"T":199} and 0.957<rank["regular_p"]<0.958,
            "Allele-specific null-rank regression differs")
    return dict(evidence_commit=STUDY,evidence_sha256=evidence,package_sha256=JAR,
                paper_role_commit="b2564670ca7f1bab0314b937dbeb587f06352231",
                public_summary_commit="7c2bd344ccab7483cee12b5ffe1420d935bf80c3"),roles

def transition(cache):
    before = {p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Starting catalog census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=qualify_package()
    record["study_evidence"], roles=qualify_study()
    audit=runpy.run_path(str(ROOT/SCRIPTS/"study_roles.py"))["audit"]
    require(audit(cache)==roles,"Whole-cohort source audit differs")
    paper, = [p for p in papers if p["paper_id"]=="P107"]
    item, = [t for t in tools if t["id"]==TOOL]
    provider, = [t for t in registry if t["id"]==TOOL]
    require(item["papers"]==IDS and item["implementation_status"]==provider["current_coverage"]=="missing",
            "Prior SNPTEST attribution or coverage differs")
    use, = [r for r in paper["tools"] if r["tool_id"]==TOOL]
    review, = [r for r in ledger["reviews"] if r["tool_id"]==TOOL and r["pmcid"]==paper["pmcid"]]
    passage=roles["papers"]["P107"]["primary"]
    require(use["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==passage["sha256"]==SOURCE_SHA
            and use["evidence_paragraph_index"]==passage["index"]==16,"Reviewed P107 methods passage differs")
    for row in (use,review):
        row.update(implementation_scope_note=NOTES["P107"],source_role_qualification=dict(
            record=SOURCE,reported_version="2.5.6",software="SNPTEST",source_role=NOTES["P107"]))
    methods={"P107":{"use_summary":use["use_summary"],"primary":dict(passage,paragraph_index=passage["index"])}}
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,
                validation_note=ACTION,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,
                current_qualification=SCOPE,public_CLI_available=True,project_adapter_available=True,
                canonical_adapter_available=True,global_CLI_dispatch_available=True,current_documentation="docs/"+GUIDE,
                source_role_qualification=SOURCE,paper_role_coverage=NOTES,new_scoped_integration_credit=1,
                original_execution_status="skipped pending private Oxford license acceptance; no original numerical execution credited",new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    frequencies=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(frequencies=={1:164,2:6,3:3,4:1,5:1,6:1},"Missing-tool frequencies differ")
    summary.update(current_effective_registry=REGISTRY,snptest_scope=SCOPE,implementation_status_counts=dict(counts))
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
                  original_execution_status="skipped pending private Oxford license acceptance; no original numerical execution credited",historical_participant_level_replay=False,
                  required_actions=ACTION,paper_notes=NOTES,covered_families=[TOOL],qualified_family_credit=1,
                  new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(v) for p,v in zip([*META[:3], META[7], SCOPE, REGISTRY], [papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("SNPTEST genotype-probability association in Alzheimer’s disease",census,DETAIL+" "+RESULTS,ACTION,GUIDE,NOTICE,prior.NOTICE)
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
