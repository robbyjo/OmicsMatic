"""Admit the independently verified READv2 kinship commands into the 250-paper catalog."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import runpy
import subprocess
import sys
import tempfile

sys.setrecursionlimit(max(3000, sys.getrecursionlimit()))
import ibdseq_catalog as prior
from readv2.catalog_intake import APPLICATIONS, admit
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import update_checksums
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, HANDOVER = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.HANDOVER
raw_git, sha, encode = prior.raw_git, prior.sha, prior.encode
BASE = "6daaf6583b9ddf20dd56e73a6e05990c411ef1a2"
SCIENCE = "8cff23b5a849b6772d8861898edcce06873dd4fd"
DIR = "docs/literature/readv2/"
SCOPE, REGISTRY, SOURCE = [DIR+n for n in ("CATALOG-SCOPE.json","REGISTRY.json","SOURCE-ROLES.json")]
ENTRY, GUIDE = "src/main/java/org/jlinalg/cli/Readv2Cli.java", "literature/readv2/README.md"
NOTICE = "readv2-notice"
ADDITIONS = DIR + "ADDITIONAL-ROLES.json"
INTAKE = ("A new source audit found 13 previously missing applications of nine tools in P002, P025, P045 and P071. "
          "These observations add nine labels to the implementation backlog.")
NATIVE = ["readv2 kinship"]
UPSTREAM = ["readv2 original"]
COMMANDS = NATIVE + UPSTREAM
STATUS = "native-subset-validated"
METHOD = ("P071 used READv2 to estimate relatedness across ancient Shimao genomes from the normalized pairwise mismatch rate. "
          "Median normalization within the three cohorts, a 50 Mb block jackknife and 20 Mb windows supported kinship estimates and first-degree subtyping.")
NOTES = ("P071 reports pairwise READv2 results in Supplementary Table 3 and uses lcMLkin, KIN and ancIBD for separate comparisons. "
         "The public OMIX007494 deposit contains 207 people. Its three cohorts contained 21, 146 and 40 people. The packaged and original callers matched across all 11,575 pairs at both block sizes. Of 103 uniquely named published rows, 101 agreed in degree and all eight first-degree subtypes agreed. With the published point estimates, the 5 Mb sensitivity analysis matched both published Z scores within 10⁻⁶ for 98 of 102 eligible pairs. The stated 50 Mb protocol matched zero of 102 at that tolerance. The precise historical command remains unknown.")
DETAIL = ("Java computes READv2 pairwise mismatch from diploid or pseudo-haploid genotypes, estimates kinship and uncertainty, "
          "and distinguishes siblings from parent–offspring among eligible first-degree pairs. The upstream adapter runs READv2 release 2.1.1 in Python.")
OVERVIEW = ("In the method paper’s Gurgy cohort, the native classifier recovered every published degree and subtype for 4,371 pairs among 94 people. "
            "The 87 first-degree pairs comprised 41 siblings, 41 parent–offspring and five unresolved pairs.")
ACTION = ("Use a SNP-major PLINK BED, BIM and FAM with consistent marker and sample order. Estimate normalization within a comparable population. "
          "First-degree subtyping requires at least 10,000 expected mismatches. The 2.1.1 interval labelled as kinship is centered on normalized P0. "
          "Convert [lower, upper] to [1 − upper, 1 − lower] for kinship. For SKIP3, restore the PLINK input or install the documented Python dependencies and pass --python to readv2 original. For FAIL2, inspect WARNINGS.md and the caller log before retrying in a fresh directory.")
NEXT = ("**Next executable priority is hapROH (P025 and P071).** Both studies used the method to call runs of homozygosity in ancient humans. "
        "P071 released its genotypes and Supplementary Table 14, which reports four ROH length classes for 171 individuals. The method authors provide a reference haplotype panel and published comparison data. "
        "HapCon uses the same package for a distinct male X-chromosome contamination estimate and requires independent validation. "
        "[P025](https://doi.org/10.1038/s41586-024-08420-x) · [P071](https://doi.org/10.1038/s41586-025-09799-x) · [Package](https://github.com/hringbauer/hapROH) · [Published reference and results](https://zenodo.org/records/4992532)")
LDHEATMAP = ("**Also queued for human GWAS analysis is LDheatmap (P175).** The Taiwan Biobank study visualized pairwise r² in regions centered on candidate variants, including an analysis of 1,487 sequenced participants. "
        "The authors release regional LD matrices for BRCA1, BRCA2 and MLH1. Individual genotype access requires Taiwan Biobank approval. "
        "The GPL-3 R package supplies a separate HapMap CEU dataset for checking genotype calculations. "
        "[P175](https://doi.org/10.1016/j.ajhg.2026.07.002) · [Released regional matrices](https://github.com/jlian121/ongoing-selection/tree/main/summary_stats/LD_iSAFE) · [LDheatmap](https://sfustatgen.github.io/LDheatmap/)")


def totals():
    old = prior.totals()
    uses=sum(len(pids) for pids in APPLICATIONS.values())
    added=len(APPLICATIONS)
    return dict(old, native=old["native"]+1, scoped_families=old["scoped_families"]+1,
                missing_labels=old["missing_labels"]-1+added, named_labels=old["named_labels"]+added,
                provider_definitions=old["provider_definitions"]+added, reviewed_uses=old["reviewed_uses"]+uses,
                observations=old["observations"]+uses)


def handover(previous):
    title, intro, *sections = previous.decode().split("\n\n")
    for a,b in [("**382 tool families**","**383 tool families**"),("134 native Java","135 native Java"),
                ("183 missing labels","191 missing labels"),("586 named tools","595 named tools"),
                ("3,011 cataloged paper–tool observations","3,024 cataloged paper–tool observations"),("ibdseq/REGISTRY.json","readv2/REGISTRY.json")]:
        require(intro.count(a)==1,"Unexpected previous handover: "+a)
        intro=intro.replace(a,b)
    current, = [s for s in sections if s.startswith("**Next executable priority is READv2")]
    old_eta, = [s for s in sections if s.startswith("**Estimated time for the remaining 183")]
    eta=old_eta
    for old,new in [("183","191"),("170 occur","174 occur"),("2.8 weeks","2.9 weeks"),
                    ("1.8–6.1","1.9–6.4"),("6.9 weeks","7.2 weeks")]:
        require(old in eta,"Missing dated ETA marker "+old)
        eta=eta.replace(old,new)
    eta=eta.replace("174 occur in one paper.", "174 occur in one paper and 10 occur in two papers. New source-reviewed tools can increase the backlog as implementations are completed.")
    require(re.findall(r"\]\(([^)]+)\)",eta)==re.findall(r"\]\(([^)]+)\)",old_eta),"Changed historical ETA links")
    queue=[s for s in sections if s.startswith(("**Other candidates.","**Higher-use vendor tools."))]
    other=[s for s in sections if s not in [current,old_eta,*queue]]
    return "\n\n".join([title,intro,DETAIL+" [Commands](readv2/README.md)",OVERVIEW+" "+NOTES+" [Study roles](readv2/PAPERS.md) · [Gurgy family benchmark](readv2/SUBTYPE.md)",INTAKE+" [Reviewed additional uses](readv2/ADDITIONAL-ROLES.json)",ACTION,NEXT,LDHEATMAP,*queue,eta,*other]).encode()


def qualify():
    paths=subprocess.check_output(["git","ls-tree","-r","--name-only",SCIENCE,"--",DIR],cwd=ROOT,text=True).splitlines()
    names=sorted(path[len(DIR):] for path in paths if path.endswith((".json",".md",".tsv")) and "CLEANUP" not in path)
    required={"ADDITIONAL-ROLES.json","STUDY-COMPARISON.json","STUDY-PRIVATE-RETENTION.json","README.md","BUILD.json","PAPERS.md","SOURCE-ROLES.json","SUBTYPE.md","SUBTYPE-PUBLICATION.json",
              "SUBTYPE-RETENTION.json","ORIGINAL-SOURCE.json","ORIGINAL-REFERENCE.json"}
    require(required.issubset(names),"Missing frozen science evidence "+str(required.difference(names)))
    hashes, reports={}, {}
    for name in names:
        raw=raw_git(SCIENCE,DIR+name)
        require(raw.replace(b"\r\n",b"\n")==(ROOT/DIR/name).read_bytes().replace(b"\r\n",b"\n"),"Scientific evidence differs: "+name)
        hashes[name]=sha(raw)
        if name.endswith(".json"):
            reports[name]=json.loads(raw)
    build=reports["BUILD.json"]
    jar=build["jar_sha256"]
    require(build["status"]=="PASS" and build["jar_bytes"]>0,"Missing packaged validation")
    require(build["tests_passed"]==len(build["tests"]) and build["tests_passed"]>=12 and build["pdf_review"]["pages"]==1 and
            reports["ORIGINAL-RETENTION.json"]["full_readback"] and reports["NATIVE-RETENTION.json"]["full_readback"],"Missing focused package tests, PDF or retained scientific outputs")
    historical=reports["ORIGINAL-SOURCE.json"]
    require(historical["tag"]=="2.1.1" and historical["commit"]=="73739bef65b3725315417e70ad8edf6aca21f7b3" and
            historical["resources"]["READ2.py"]["sha256"]=="63e8915a9887b756173547d0655611a796450cc5cef28c17f79daff4ad1e3134","Historical runtime identification differs")
    native=reports["NATIVE-COMPARISON.json"]
    counts={name:p["pairs"] for name,p in native["profiles"].items()}
    require(native["status"]=="PASS" and native["jar_sha256"]==jar and
            counts=={"median-genome":91,"mean-windows":91,"max-2pow":91,"external":91,
                     "diploid-jackknife":2145,"diploid-window-mean":2145,"diploid-default":2145} and
            all(p["fields_checked"]==19*p["pairs"] for p in native["profiles"].values()),"Native marker and relationship comparisons differ")
    engine=reports["ORIGINAL-COMPARISON.json"]
    require(engine["status"]=="PASS" and engine["final_jar_sha256"]==jar and engine["individuals"]==14 and
            engine["loci"]==1151240 and set(engine["cases"])=={"median-genome","mean-windows","max-2pow","external"} and
            all(p["reported_pairs"]==91 and set(p["products"])=={"Read_Results.tsv","meansP0_AncientDNA_normalized_READv2","READ.pdf"} for p in engine["cases"].values()),
            "Original caller panel or packaged products differ")
    oracle=reports["STUDY-ORACLE.json"]
    require(oracle["status"]=="PASS" and oracle["original_sex_chromosome_markers"]==82374 and
            oracle["sex_chromosome_nonmissing_calls"]==0 and sum(g["pairs_verified"] for g in oracle["groups"].values())==11575 and
            all(g["compared_overlap_counts_exact"] and g["largest_raw_P0_error"]<1e-12 and g["largest_normalized_P0_error"]<1e-12 for g in oracle["groups"].values()),
            "Independent Shimao genotype statistics differ")
    study_panels=reports["STUDY-PANELS.json"]
    require(study_panels["original_samples"]==207 and study_panels["autosomal_markers"]==1150639 and
            study_panels["source_table_rows"]==104 and
            [(p["samples"],p["candidate_pairs"]) for p in study_panels["cohorts"].values()]==[(21,210),(146,10585),(40,780)],
            "P071 publication or genotype materials differ")
    comparison=reports["STUDY-COMPARISON.json"]
    resolved=comparison["direct_50Mb_vs_published"]["resolved"]
    require(comparison["status"]=="PASS" and comparison["jar_sha256"]==jar and
            (resolved["pairs"],resolved["same_reported_degree"],resolved["same_first_degree_subtypes"])==(103,101,8) and
            reports["STUDY-PRIVATE-RETENTION.json"]["complete_member_readback"],"Shimao published-family or custody results differ")
    for mode in ("source_vs_native","source_vs_native_sensitivity"):
        require(sum(outputs["Read_Results.tsv"]["pairs"] for outputs in comparison[mode].values())==11575 and
                all(v["same_pair_set"] and v["same_columns"] and not v["discrepant_fields"] and
                    all(delta==0 for delta in v["maximum_absolute_difference"].values())
                    for outputs in comparison[mode].values() for v in outputs.values()),"Final direct/native study comparison differs")
    uncertainty=reports["STUDY-UNCERTAINTY.json"]["results"]
    require({k:(v["compared"],v["both_Z_within_1e_minus_6"]) for k,v in uncertainty.items()}==
            {"native":(102,0),"native-5mb":(102,98)},"Shimao published uncertainty discrepancy changed")
    subtype=reports["SUBTYPE-PUBLICATION.json"]
    require(subtype["status"]=="PASS_WITH_PUBLISHED_INTERVAL_CONVENTION_DIFFERENCE" and
            subtype["package_sha256"]==jar and subtype["individuals"]==94 and
            subtype["degree_agreement"]==subtype["all_subtype_agreement"]==subtype["all_pairs"]==4371 and
            subtype["literal_published_interval_agreement"]==0 and subtype["one_minus_reversed_intervals_matching"]==4371 and
            subtype["z_agreement_at_1e_9"]==subtype["z_numeric_compared"]=={"zUp":426,"zDown":4371} and
            subtype["published_first_degree_subtypes"]=={"Parent-offspring":41,"Siblings":41,"N/A":5} and
            reports["SUBTYPE-RETENTION.json"]["all_members_fully_read"],"Published Gurgy comparison differs")
    roles=reports["SOURCE-ROLES.json"]
    require(roles["screened"]==250 and roles["direct"]==["P071"] and roles["results"]["P071"]["citations"]==["CR66"] and [x["paragraph"] for x in roles["results"]["P071"]["passages"]]==[23,25],"Corpus roles differ")
    return dict(evidence_commit=SCIENCE,evidence_sha256=hashes,jar_sha256=jar,jar_bytes=build["jar_bytes"],
                source_commit=build["implementation_commit"],public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    with tempfile.TemporaryDirectory() as check:
        outfile=Path(check)/"roles.json"
        runpy.run_path(str(ROOT/"tools/literature/readv2/study_roles.py"))["main"](cache,outfile)
        scan=json.loads(outfile.read_bytes())
    require(scan==json.loads((ROOT/SOURCE).read_bytes()),"Source re-audit differs")
    record=qualify()
    source=scan["results"]["P071"]
    loc,=[p for p in source["passages"] if p["paragraph"]==23]
    paper,=[p for p in papers if p["paper_id"]=="P071"]
    item,=[x for x in tools if x["id"]=="read-kinship"]
    provider,=[x for x in registry if x["id"]=="read-kinship"]
    require(item["papers"]==["P071"] and item["implementation_status"]==provider["current_coverage"]=="missing","Unexpected previous status")
    event,=[r for r in paper["tools"] if r["tool_id"]=="read-kinship"]
    review,=[r for r in ledger["reviews"] if r["tool_id"]=="read-kinship" and r["pmcid"]==paper["pmcid"]]
    require(event["evidence_paragraph_sha256"]==review["evidence_paragraph_sha256"]==loc["sha256"] and loc["paragraph"]==23,"P071 locator changed")
    for row in (event,review):
        row.update(use_summary=METHOD,implementation_scope_note=NOTES)
        row["source_role_qualification"]=dict(row.get("source_role_qualification",{}),record=SOURCE,
              role=source["role"],references=source["citations"],reported_version="v.2",qualified_releases=["2.1.1"],methods_paragraphs=[23,25])
    for row in (provider,item):
        row.setdefault("superseded_coverage_notes",[]).append(row["coverage_note"])
    provider.update(current_coverage=STATUS,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=STATUS,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,current_qualification=SCOPE,
                public_CLI_available=True,project_adapter_available=True,canonical_adapter_available=True,global_CLI_dispatch_available=True,
                current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,paper_role_coverage={"P071":NOTES},
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    proof=runpy.run_path(str(ROOT/"tools/literature/readv2/additional_roles.py"))["audit"](cache)
    require(proof==json.loads((ROOT/ADDITIONS).read_bytes()) and proof["screened"]==250 and proof["reviewed_new_observations"]==13 and proof["new_named_labels"]==9,"Additional corpus audit differs")
    groups=admit(papers,tools,registry,ledger,proof,ADDITIONS)
    n=totals()
    counts=Counter(t["implementation_status"] for t in tools)
    missing_by_papers=Counter(len(t["papers"]) for t in tools if t["implementation_status"]=="missing")
    require(missing_by_papers=={1:174,2:10,3:3,4:1,5:1,6:2},"Missing label frequency distribution differs")
    summary.update(current_effective_registry=REGISTRY,readv2_scope=SCOPE,readv2_additional_source_roles=ADDITIONS,implementation_status_counts=dict(counts),
                   distinct_named_tools=n["named_labels"],reviewed_tool_uses=n["reviewed_uses"],paper_tool_observations=n["observations"])
    summary["integration_family_counts"].update(native=n["native"],upstream=n["upstream"],scoped=n["scoped_families"],including_existing_adapters=n["scoped_families"]+counts["existing-adapter"])
    checked=reconcile_named_coverage(tools,registry)
    require(not any(checked["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"New census differs")
    for rows,key,path in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[path])
        old=old["reviews"] if path==META[7] else old
        require([x for x in old if x[key] not in {"read-kinship",*APPLICATIONS}]==[x for x in rows if x[key] not in {"read-kinship",*APPLICATIONS}],"Unrelated row changed in "+path)
    def unrelated(rows):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"] not in {"read-kinship",*APPLICATIONS}]) for p in rows]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper changed")
    record.update(counts=n,previous_catalog=BASE,status=STATUS,previous_status="missing",applied_papers=["P071"],
                 new_observations=13,missing_labels_by_paper_count=missing_by_papers,additional_role_record=ADDITIONS,added_named_labels=sorted(APPLICATIONS),
                 newly_reviewed_paper_uses={tid:sorted(ids) for tid,ids in APPLICATIONS.items()},implementation_scope=DETAIL,required_actions=ACTION,paper_notes={"P071":NOTES},
                 covered_families=["read-kinship"],qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(o) for p,o in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,record,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    census=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("READv2 relatedness estimates in ancient human genomes",census,DETAIL+" "+OVERVIEW+" "+NOTES+" "+INTAKE,ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,{"P071":METHOD}),*groups],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--apply",action="store_true")
    args=p.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),sort_keys=True))
