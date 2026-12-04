"""Replay the two MetaboAnalyst proteomics uses against the complete fixed cohort."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import seqminer2_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import read, encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "a3ce4f8c720eba9d8a77edda14d1dfbd52156a6f"
DIR = "docs/literature/metaboanalyst-proteomics/"
SOURCE, QUAL, REGISTRY = (DIR+n+".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY = "src/main/java/org/jlinalg/cli/MetaboAnalystCli.java"
SCOPE = "Native two-group protein t-tests and published-table threshold checks, with an upstream MetaboAnalyst workflow for imputation, normalization and release-specific test behavior."
ACTION = "Record the variance assumption, missing-value policy and group labels. The mouse study's two thresholds disagree for SNAA. The prostate study's published p-values differ from Welch tests on its deposited normalized matrix."


NAMES = {"fragpipe":"FragPipe","msfragger":"MSFragger","peptideprophet":"PeptideProphet","proteinprophet":"ProteinProphet"}


def totals():
    return dict(prior.totals(),named_labels=480,provider_definitions=519,observations=2804,reviewed_uses=2616,
                pending_uses=188,scoped_families=257,upstream=206,missing_labels=202)


def transition(cache):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
            for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Previous catalog differs")
    src=read(ROOT/SOURCE)
    verify_roles(papers,cache,src,patterns={tid:re.compile(r"\b"+tid+r"\b",re.I) for tid in ["metaboanalyst",*NAMES]})
    roles=src["roles"]["metaboanalyst"]
    q=read(ROOT/QUAL)
    require(q["p005"]["rows"]==1871 and q["p005"]["p_lt_005"]==1330 and q["p005"]["neg_log10_gt_13"]==1331 and
            q["p005"]["cutoff_difference"]==["Q9DB05_SNAA_MOUSE"],"Mouse protein thresholds differ")
    require(q["figure3"]["normalized_rows"]==3199 and q["figure3"]["published"]==3198 and
            q["figure3"]["matched_welch"]==0 and q["figure3"]["missing_from_figure"]==["PXN"] and
            q["p133"]["p_lt_005"]==615 and q["figure3"]["author_diagnostic_rows"]==3194 and "essentially constant" in q["figure3"]["author_full_error"],
            "Published prostate source data comparison differs")
    require(all(q[name]["p"]<2e-12 and q[name]["stat"]<2e-9 for name in
                ["native_welch","native_pooled","upstream5","upstream6","quantile"]) and
            q["raw"]["input"]==3857 and q["raw"]["retained"]==3592 and q["raw"]["imputed"]>0 and
            q["raw"]["max_p_error"]<2e-12 and q["raw"]["max_matrix_error"]<1e-11,"Runtime comparison differs")
    require(q["constant5"]["p"] is None and q["constant6"]["p"]>0 and q["controls"]==dict(missing_source_exit=3,wrong_source_exit=2),
            "Release-specific fallback or failure control differs")
    definition=next(v for v in registry if v["id"]=="metaboanalyst")
    tool=next(v for v in tools if v["id"]=="metaboanalyst")
    require(definition["current_coverage"]==tool["implementation_status"]=="missing" and set(tool["papers"])==roles.keys(),"Previous coverage differs")
    definition.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=SCOPE)
    tool.update(definition,implementation_status=definition["current_coverage"],implementation_source=ENTRY,implementation_scope=SCOPE,
                current_documentation="docs/metaboanalyst.md",current_qualification=QUAL,source_role_qualification=SOURCE,
                source_roles_reviewed=2,public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_native_family_credit=0,new_upstream_family_credit=1,validation_note="Both source tables, original R functions, authors' Welch analysis and a public FragPipe input matrix.")
    rendered=review_uses(papers,ledger,"metaboanalyst",roles,SOURCE)
    groups=[(tool,rendered)]
    for tid,name in NAMES.items():
        rr=src["roles"][tid]
        require(all(v["id"]!=tid for v in tools+registry),"Search software already registered")
        scope="Original-runtime integration pending. See the source-reviewed proteomics workflows."
        definition=dict(id=tid,name=name,pattern=r"\b"+name+r"\b",role=next(iter(rr.values()))["role"],
                        current_coverage="missing",existing_source=None,coverage_note=scope)
        registry.append(definition)
        row=dict(definition,paper_count=len(rr),papers=sorted(rr),implementation_status="missing",
                 implementation_source=None,implementation_scope=scope,source_roles_reviewed=len(rr),
                 public_CLI_available=False,global_CLI_dispatch_available=False,source_role_qualification=SOURCE,
                 current_documentation="docs/metaboanalyst.md",new_scoped_integration_credit=0,new_native_family_credit=0,new_upstream_family_credit=0)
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
    summary.update(current_effective_registry=REGISTRY,metaboanalyst_proteomics_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=257,native=51,upstream=206,including_existing_adapters=257+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Published counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("MetaboAnalyst protein abundance comparisons",
            "250 papers · 257 validated tool families (51 native, 206 upstream) · 2,616 reviewed observations · 188 pending observations · 202 missing labels",
            SCOPE,ACTION,"metaboanalyst.md","metaboanalyst-proteomics-notice","seqminer2-genotype-notice")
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
