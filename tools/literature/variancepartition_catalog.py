"""Verify variancePartition study coverage and register the separately named dreamlet and crumblr workflows."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import prophet_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import read, encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "d3a35db903edb5d85979fd98639443044bc6373f"
DIR = "docs/literature/variancepartition/"
SOURCE, QUAL, REGISTRY = (DIR+n+".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY = "src/main/java/org/jlinalg/cli/VariancePartitionCli.java"
SCOPE = "Native single-predictor fractions, variancePartition 1.33.11 mixed and weighted models, and the original 1.24.0 repeated-measures dream count workflow."
ACTION = "Check the measurement scale and reference level before fitting. The original cortical raw pseudobulk requires access, and the nutrition archive provides transformed MAGs and raw transcript counts. Read stage warnings before interpretation."
NAMES = {"dreamlet":"dreamlet","crumblr":"crumblr"}

def totals():
    return dict(prior.totals(),named_labels=482,provider_definitions=521,observations=2811,reviewed_uses=2625,
                pending_uses=186,scoped_families=260,upstream=209,missing_labels=201)

def transition(cache):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
            for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Previous catalog differs")
    src=read(ROOT/SOURCE)
    verify_roles(papers,cache,src,patterns={tid:re.compile(r"\b"+tid+r"\b",re.I) for tid in ["variancepartition",*NAMES]})
    roles=src["roles"]["variancepartition"]
    q=read(ROOT/QUAL)
    require(q["samples"]==350 and q["participants"]==117 and q["native"]["fraction_cells"]==1674 and
            q["fractions"]["fraction_cells"]==288 and q["weighted"]["fraction_cells"]==192 and
            all(q[k]["max_absolute_difference"]<1e-10 for k in ["native","fractions","weighted","voom_weights"]) and
            q["voom_weights"]["cells"]==33600 and len(q["dream"])==2 and
            all(v["cells"]==576 and v["max_absolute_difference"]<1e-10 for v in q["dream"].values()),"Independent model results differ")
    require(q["cortex_expression"]["rows"]==1295294 and q["cortex_expression"]["subclass_age_cells"]==104 and
            q["cortex_expression"]["maximum_fraction_sum_error"]<1e-12 and
            all(v["rows"]==837 and v["max_BH_difference"]<1e-12 for v in q["published_MAG"].values()),"Published tables differ")
    require(q["controls"]["missing_library_exit"]==3 and q["controls"]["unsupported_formula_exit"]==2 and
            q["controls"]["withheld_partial_results"],"Dependency or failure controls differ")
    refs=read(ROOT/(DIR+"REFERENCE-GCS.json"))
    require(len(refs)==6 and all(v["full_generation_readback"] and len(v["sha256"])==64 for v in refs.values()),"Reference verification differs")
    definition=next(v for v in registry if v["id"]=="variancepartition")
    tool=next(v for v in tools if v["id"]=="variancepartition")
    require(definition["current_coverage"]==tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys(),"Previous coverage differs")
    definition.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=SCOPE)
    tool.update(definition,implementation_status=definition["current_coverage"],implementation_source=ENTRY,implementation_scope=SCOPE,
                current_documentation="docs/variance-partition.md",current_qualification=QUAL,source_role_qualification=SOURCE,
                source_roles_reviewed=2,public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_native_family_credit=0,new_upstream_family_credit=1,validation_note="Both reported package versions, original study supplements, 350 public trial samples, direct original fits and native fraction comparison.")
    rendered=review_uses(papers,ledger,"variancepartition",roles,SOURCE)
    groups=[(tool,rendered)]
    for tid,name in NAMES.items():
        rr=src["roles"][tid]
        require(all(v["id"]!=tid for v in tools+registry),"Companion workflow already registered")
        scope="Original-runtime integration pending. See the independently reviewed study roles and distinguish these tools from variancePartition."
        definition=dict(id=tid,name=name,pattern=r"\b"+name+r"\b",role=next(iter(rr.values()))["role"],
                        current_coverage="missing",existing_source=None,coverage_note=scope)
        registry.append(definition)
        row=dict(definition,paper_count=len(rr),papers=sorted(rr),implementation_status="missing",
                 implementation_source=None,implementation_scope=scope,source_roles_reviewed=len(rr),
                 public_CLI_available=False,global_CLI_dispatch_available=False,source_role_qualification=SOURCE,
                 current_documentation="docs/variance-partition.md",new_scoped_integration_credit=0,new_native_family_credit=0,new_upstream_family_credit=0)
        tools.append(row)
        for paper in papers:
            if paper["paper_id"] in rr:
                role=rr[paper["paper_id"]]; anchor=role["named_paragraphs"][0]
                paper["tools"].append(dict(tool_id=tid,tool=name,usage_context="analysis-method-description",
                                          evidence_paragraph_sha256=anchor["paragraph_sha256"],
                                          evidence_locator=paper["fulltext_url"]+" (section: "+anchor["section"]+")"))
        groups.append((row,review_uses(papers,ledger,tid,rr,SOURCE)))
    summary.update(paper_tool_observations=sum(len(p["tools"]) for p in papers),distinct_named_tools=len(tools))
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,variancepartition_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=260,native=51,upstream=209,including_existing_adapters=260+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Published counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("Variance partitioning and repeated-measures tests",
            "250 papers · 260 validated tool families (51 native, 209 upstream) · 2,625 reviewed observations · 186 pending observations · 201 missing labels",
            SCOPE,ACTION,"variance-partition.md","variancepartition-notice","prophet-identification-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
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
