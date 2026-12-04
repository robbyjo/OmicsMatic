"""Publish the native MAJIQ-CAT table comparison for the original AJHG study cohort."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

import crumblr_catalog as prior
import majiq_catalog as original
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS=prior.ROOT,prior.META,prior.DATA,prior.SUMS
BASE="5c9aafec11e5428f635c379f0d019ee5026e0823"
DIR="docs/literature/majiq-cat/"
QUAL,REGISTRY=DIR+"QUALIFICATION.json",DIR+"REGISTRY.json"
ENTRY="src/main/java/org/jlinalg/cli/MajiqCatCli.java"
SCOPE=("Native comparison of consistent and inadequately represented splicing events across tissues, "
       "with study-specific gene filters, per-tissue denominators and any/all accessible tissue counts.")
ACTION=("Recover the original public event tables and check symbols without consistent events. "
        "The historical AJHG panel was recovered. Percentages from the public event tables differ from the historical portal figure.")


def totals():
    return dict(prior.totals(),native=53,scoped_families=263,missing_labels=198)


def transition(cache):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Previous catalog differs")
    source=original.census(papers,cache)
    require(source==read(ROOT/original.SOURCE),"MAJIQ-family source anchors differ from the reviewed corpus")
    roles=source["roles"]["majiq-cat"]
    require(set(roles)=={"P223"},"Unexpected MAJIQ-CAT paper population")
    qual=read(ROOT/QUAL)
    require(qual["panel"]==2484 and qual["gene_tissue_cat_flags"]==54051 and qual["mismatched_flags"]==0 and
            qual["tissue_comparisons"]==qual["digitized_figure"]["points"]==30 and qual["fibroblasts_lowest_in_regions"]==10,
            "The original public study comparison has incomplete verification")
    refs=read(ROOT/(DIR+"REFERENCE-GCS.json"))
    require(len(refs)==7 and all(v["full_generation_readback"] and v["bytes"]>0 and v["generation"].isdigit()
                                and len(v["sha256"])==64 for v in refs.values()),"Incomplete reference recovery")
    tool=next(t for t in tools if t["id"]=="majiq-cat")
    definition=next(t for t in registry if t["id"]=="majiq-cat")
    require(tool["implementation_status"]=="missing" and tool["papers"]==["P223"],"Unexpected previous tool status")
    definition.update(current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=SCOPE)
    tool.update(definition,implementation_status=definition["current_coverage"],implementation_source=ENTRY,
                implementation_scope=SCOPE,validation_note="All 54,051 native tissue flags agreed with the independent SQL join.",
                current_documentation="docs/majiq-cat.md",current_qualification=QUAL,public_CLI_available=True,
                global_CLI_dispatch_available=True,new_scoped_integration_credit=1,new_native_family_credit=1)
    paper=next(p for p in papers if p["paper_id"]=="P223")
    use,=[u for u in paper["tools"] if u["tool_id"]=="majiq-cat"]
    review,=[u for u in ledger["reviews"] if u["tool_id"]=="majiq-cat" and u["pmcid"]==paper["pmcid"]]
    for r in (use,review):
        r["implementation_scope_note"]=SCOPE+" "+ACTION
        r["source_role_qualification"]["implementation_qualification"]=QUAL
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,majiq_cat_qualification=QUAL,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=263,native=53,upstream=210,including_existing_adapters=263+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog accounting differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("MAJIQ-CAT comparison of neurological gene splicing",
            "250 papers · 263 validated tool families (53 native, 210 upstream) · 2,625 reviewed observations · 186 pending observations · 198 missing labels",
            SCOPE,ACTION,"majiq-cat.md","majiq-cat-notice","crumblr-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,roles)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
