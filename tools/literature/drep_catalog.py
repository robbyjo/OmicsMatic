"""Publish the qualified native and original dRep 2.6.2 operations for two existing paper records."""
import argparse
from collections import Counter
import json
from pathlib import Path

import finestructure_catalog as prior
from catalog_count_invariants import validate
from catalog_current_coverage import reconcile_named_coverage
from catalog_fixed_cohort import verify_fixed_cohort
from drep.source_roles import audit
from illumina_study_catalog import update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS,HANDOVER=prior.ROOT,prior.META,prior.DATA,prior.SUMS,prior.HANDOVER
raw_git,sha=prior.raw_git,prior.sha
BASE="f82109eb86ccca45eb6c71ebc7f75e7c689f1c01"
SCIENCE="839692cb1cc35b9ba4f350072a5afa5576745330"
DIR="docs/literature/drep/"
SOURCE,SCOPE,REGISTRY=[DIR+n for n in ("SOURCE-ROLES.json","CATALOG-SCOPE.json","REGISTRY.json")]
ENTRY="src/main/java/org/jlinalg/cli/DrepCli.java"
NOTICE,GUIDE="drep-notice","literature/drep/README.md"
NATIVE=["drep "+op for op in ("genome-info","filter","primary-clusters","secondary-clusters","choose")]
UPSTREAM=["drep compare-original","drep dereplicate-original"]
COMMANDS=NATIVE+UPSTREAM
METHODS={"P037":"Used dRep 2.6.2 to compare and dereplicate metagenome-assembled genomes at 99% secondary ANI.",
         "P054":"Used dRep 2.6.2 at 95% secondary ANI and 40% minimum alignment coverage. The resulting secondary cluster IDs extended the GTDB R220 abundance catalog."}
NOTES={"P037":"All 1,000 final published quality rows passed the tested thresholds. The check used numerical Tables 1 and 2, with zero clinical sequences. Candidate-level clusters were unavailable.",
       "P054":"Ten Danish soil archaeal genomes formed five clusters. All nine direct and packaged tables matched exactly. Four of five selected representatives matched the published roster. All 45 pairwise assignments agreed with independent GTDB R232 species labels."}
DETAIL=("dRep groups assemblies and selects representatives. Native Java computes assembly statistics, filters quality, clusters supplied Mash or ANI tables, "
        "and scores representatives. Original dRep 2.6.2 workflows compare and dereplicate FASTAs with its installed tools.")
ACTION=("Preserve source genome names, quality provenance and ANI/coverage settings. Exact score ties depend on row order. "
        "SKIP3 identifies a missing input or runtime. FAIL2 identifies invalid input or an unsuccessful original comparison.")
PRIORITY=("**Next multi-paper opportunity is MetaBAT2.** Both P037 and P054 name version 2.12.1. The Danish atlas used its contig-depth utility before binning. "
          "The historical release and the checked environmental assemblies make an independent nonclinical comparison feasible. Reproducing historical bins also needs original sample-level contig coverage. "
          "Higher-frequency gaps are MaxQuant (six papers), Guppy (five), DRAGEN (four), and BCLConvert, Revvity Harmony and MSFragger (three each). Qualification needs their program-specific release, runtime, hardware or licensed artifacts. "
          "[Available MetaBAT2 releases](https://bioconda.github.io/recipes/metabat2/README.html) · [Danish atlas Methods](https://www.nature.com/articles/s41586-025-09794-2)")
EVIDENCE=["BUILD.json","NATIVE-LINKAGE.json","NATIVE-QUALITY.json","ADAPTER-DIAGNOSTICS.json","ORIGINAL-COMPARISON.json",
          "ORIGINAL-ENVIRONMENT.json","ORIGINAL-REFERENCES.json","SOURCE-ROLES.json","STUDY-COMPARISON.json","STUDY-REFERENCES.json"]


def totals():
    old=prior.totals()
    return dict(old,native=old["native"]+1,scoped_families=old["scoped_families"]+1,missing_labels=old["missing_labels"]-1)


def handover(raw):
    title,intro,*sections=raw.decode().split("\n\n")
    for old,new in [("**337 tool families**","**338 tool families**"),("102 native Java","103 native Java"),
                    ("221 missing labels","220 missing labels"),("finestructure/REGISTRY.json","drep/REGISTRY.json")]:
        require(intro.count(old)==1,"Baseline handover census differs")
        intro=intro.replace(old,new)
    outdated="CIBERSORTx bulk deconvolution in P046 and P148 remains pending."
    fixed="The public CIBERSORTx comparisons are documented above. Fresh licensed inference was skipped at the user’s request."
    require(raw.decode().count(outdated)==1,"Historical CIBERSORTx handover text differs")
    sections=[s.replace(outdated,fixed) for s in sections]
    last,=[s for s in sections if s.startswith("**Next source-review opportunity is dRep.")]
    eta,=[s for s in sections if s.startswith("**Estimated time for the remaining 221 named tools.")]
    links=eta[eta.index("[2026-11-23]"):]
    estimate=("**Estimated time for the remaining 220 named tools.** Between November 23 and December 7, 117 tools from the original missing list became validated. "
              "That rate would cover a fixed list of 220 in about 3.8 weeks. The two individual weeks resolved 30 and 88 tools, equivalent to 2.5–7.3 weeks before access delays. "
              "Across the three linked snapshots, the backlog fell by 37 after newly discovered tools were included, equivalent to about 12 weeks if the net pace continues. "
              "Of the 220 outstanding labels, 206 occur in one paper. Release, data and licensing availability leave the completion date uncertain. "+links)
    notes="\n".join("- **"+k+"** "+v for k,v in NOTES.items())
    detail=DETAIL+" [Commands](drep/README.md) · [Paper results](drep/PAPERS.md)"
    return "\n\n".join([title,intro,detail,notes,ACTION,PRIORITY,estimate,*[s for s in sections if s not in (last,eta)]]).encode()


def qualify():
    data={}
    evidence={}
    for name in EVIDENCE:
        content=raw_git(SCIENCE,DIR+name)
        data[name]=json.loads(content)
        require(data[name]==json.loads((ROOT/DIR/name).read_bytes()),"Published evidence differs: "+name)
        evidence[name]=sha(content)
    build=data["BUILD.json"]
    require(build["status"]=="PASS" and build["total_tests"]==sum(build["unit_and_regression_test_counts"].values())==12 and
            not build["hosted_actions_used"] and set(build["packaged_commands"])=={c.split()[1] for c in COMMANDS},"Packaged commands or tests differ")
    for name,digest in build["implementation_files"].items():
        require(sha(raw_git(build["tested_implementation_commit"],name))==digest,"Implementation source differs: "+name)
    linkage,quality,adapter,original,study=[data[n] for n in ("NATIVE-LINKAGE.json","NATIVE-QUALITY.json","ADAPTER-DIAGNOSTICS.json","ORIGINAL-COMPARISON.json","STUDY-COMPARISON.json")]
    require(all(r["status"]=="PASS" and r.get("jar_sha256",r.get("producer_sha256"))==build["jar_sha256"] for r in [linkage,quality,adapter,original,study]),"Producer identity differs")
    require(linkage["identical_semantic_results"] and linkage["total_assignments"]==2820 and quality["identical_platform_results"] and
            [quality[v] for v in ["scores_compared","representatives_compared","filter_decisions_compared"]]==[288,48,360],"Independent native results differ")
    cases=original["direct_versus_packaged"]
    tables=[t for c in cases.values() for t in c["data_tables"].values()]
    require(len(cases)==6 and len(tables)==43 and all(t["all_fields_equal"] and t["same_row_order"] for t in tables)
            and sum(t["rows"]*t["fields_per_row"] for t in tables)==1290,"Original release comparisons differ")
    require(len(adapter["cases"])==10 and all(r["actual_exit"]==r["expected_exit"] for r in adapter["cases"]),"Adapter diagnostics differ")
    q,s=study["p037"],study["p054"]
    require(q["clinical_sequence_files_read"]==0 and q["published_final_MAGs"]==q["native_rows_retained"]==1000 and q["native_numeric_fields_exact"]==5000 and q["prevalence_table"]["observed_visits"]==707,"Published quality comparison differs")
    require(s["panels"]==10 and s["original_secondary_clusters"]==5 and s["known_different_pairs_reproduced"]==10
            and s["picked_representatives_matching_published"]==4 and s["both_same_as_species"]+s["both_different_as_species"]==45
            and all(t["bytes_identical"] and t["ordered_fields_exact"] for t in s["source_direct_and_packaged"].values())
            and len(s["source_direct_and_packaged"])==9 and all(t["maximum_absolute_error"]==0 for t in s["native_scores"].values()),"Danish scientific scope differs")
    for path,key,count in [("ORIGINAL-REFERENCES.json","files",13),("STUDY-REFERENCES.json","objects",18)]:
        objects=data[path][key]
        values=objects.values() if isinstance(objects,dict) else objects
        require(len(objects)==count and all(r["full_generation_readback_verified"] and r["generation"] and r["sha256"] for r in values),"Reference readback differs")
    return dict(jar_sha256=build["jar_sha256"],jar_bytes=build["jar_bytes"],source_commit=build["tested_implementation_commit"],
                evidence_sha256=evidence,public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM)


def paper_uses(papers,ledger,record):
    for p in papers:
        pid=p["paper_id"]
        if pid not in METHODS:continue
        src=record["applied"][pid]
        require(p["pmcid"]==src["pmcid"] and p["xml_sha256"]==src["xml_sha256"],"Paper identity differs")
        rows=[r for r in p["tools"] if r["tool_id"]=="drep"]
        reviews=[r for r in ledger["reviews"] if r["pmcid"]==p["pmcid"] and r["tool_id"]=="drep"]
        require(len(rows)==len(reviews)==1 and all(r["evidence_paragraph_sha256"]==src["evidence"][0]["paragraph_sha256"] for r in rows+reviews),"Original method locator differs")
        for r in rows+reviews:
            r.update(use_summary=METHODS[pid],implementation_scope_note=NOTES[pid],
                     source_role_qualification=dict(record=SOURCE,role="applied",reported_version="2.6.2"))


def transition(cache):
    before={p:raw_git(BASE,p) for p in [*META,SUMS,HANDOVER,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[p]) for p in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Baseline census differs")
    verify_fixed_cohort(ROOT,ROOT/DATA,papers)
    record=audit(cache)
    require(record==json.loads((ROOT/SOURCE).read_bytes()) and set(record["applied"])==set(METHODS),"Study sources differ")
    scope=qualify()
    item,=[r for r in tools if r["id"]=="drep"]
    provider,=[r for r in registry if r["id"]=="drep"]
    require(item["papers"]==list(METHODS) and item["implementation_status"]==provider["current_coverage"]=="missing","Prior family status differs")
    paper_uses(papers,ledger,record)
    status="native-subset-validated"
    provider.update(current_coverage=status,existing_source=ENTRY,coverage_note=DETAIL)
    item.update(provider,implementation_status=status,implementation_source=ENTRY,implementation_scope=DETAIL,validation_note=ACTION,
                public_commands=COMMANDS,native_commands=NATIVE,upstream_commands=UPSTREAM,public_CLI_available=True,global_CLI_dispatch_available=True,
                current_qualification=SCOPE,source_role_qualification=SOURCE,paper_role_coverage=NOTES,current_documentation="docs/"+GUIDE,
                new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    n=totals();statuses=Counter(r["implementation_status"] for r in tools)
    require(sum(r["implementation_status"]=="missing" and len(r["papers"])==1 for r in tools)==206,"Singleton backlog changed")
    summary.update(current_effective_registry=REGISTRY,drep_scope=SCOPE,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=n["scoped_families"],native=n["native"],including_existing_adapters=n["scoped_families"]+statuses["existing-adapter"])
    checks=reconcile_named_coverage(tools,registry)
    require(not any(checks["provider_fields_corrected"].values()) and validate(papers,tools,summary,ledger,registry)==n,"New census differs")
    for items,key,name in [(tools,"id",META[1]),(registry,"id",prior.REGISTRY),(ledger["reviews"],"tool_id",META[7])]:
        old=json.loads(before[name])
        if name==META[7]:old=old["reviews"]
        require([r for r in old if r[key]!="drep"]==[r for r in items if r[key]!="drep"],"Unrelated record changed: "+name)
    def unrelated(pp):
        return [dict(p,tools=[r for r in p["tools"] if r["tool_id"]!="drep"]) for p in pp]
    require(unrelated(papers)==unrelated(json.loads(before[META[0]])),"Unrelated paper changed")
    scope.update(counts=n,previous_catalog=BASE,status=status,previous_status="missing",applied_papers=list(METHODS),new_observations=0,
                 quantitatively_checked_papers=list(METHODS),implementation_scope=DETAIL,required_actions=ACTION,paper_notes=NOTES,
                 qualified_family_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    after={p:encode(obj) for p,obj in zip([*META[:3],META[7],SCOPE,REGISTRY],[papers,tools,summary,ledger,scope,registry])}
    after[HANDOVER]=handover(before[HANDOVER])
    counts=(f'{n["papers"]} papers · {n["named_labels"]} named tools · {n["scoped_families"]} validated families '
            f'({n["native"]} native, {n["upstream"]} upstream) · {n["reviewed_uses"]:,} of {n["observations"]:,} uses reviewed · {n["missing_labels"]} missing labels')
    notice=("dRep genome dereplication",counts,DETAIL+" "+" ".join(k+" "+v for k,v in NOTES.items()),ACTION,GUIDE,NOTICE,prior.NOTICE)
    after.update(publish_review_views(before,META,papers,tools,summary,[(item,METHODS)],"dRep",notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True);p.add_argument("--apply",action="store_true")
    a=p.parse_args()
    before,after=transition(a.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,a.apply)
    print(json.dumps(totals(),sort_keys=True))
