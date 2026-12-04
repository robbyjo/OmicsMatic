"""Publish two verified PredictDB operations without duplicating two existing paper reviews."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import chimerax_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT,META,DATA,SUMS=previous.ROOT,previous.META,previous.DATA,previous.SUMS
BASE="2e6b3bdee90ebb3617fd83988b555101ba6b2975"
DIR="docs/literature/predictdb/"
SOURCE,QUAL,REGISTRY=(DIR+name+".json" for name in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY="src/main/java/org/jlinalg/cli/PredictDbCli.java"
SCOPE=("Original PredictDB v7 nested-CV elastic-net training, TSS-centered windows, covariance and selected SQLite export. "
       "Native Java model selection applies ancestry-wide BH or deposited q values to original PredictDB performance tables.")
ACTION=("Supply the complete correction family when recomputing FDR. Inspect gene-level discrepancies with the published brain tables. "
        "Retraining the 484-donor valve cohort requires approved access to its paired genotype, expression and covariate data.")

def totals():
    return dict(previous.totals(),scoped_families=265,upstream=212,missing_labels=196)

def transition(cache):
    before={n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT) for n in [*META,SUMS,previous.REGISTRY]}
    papers,tools,summary,ledger,registry=[json.loads(before[n]) for n in [*META[:3],META[7],previous.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==previous.totals(),"Unexpected previous catalog")
    tool=next(t for t in tools if t["id"]=="predictdb")
    definition=next(t for t in registry if t["id"]=="predictdb")
    records=read(ROOT/SOURCE)
    verify_roles(papers,cache,records,patterns={"predictdb":re.compile(definition["pattern"],re.I)})
    roles=records["roles"]["predictdb"]
    require(set(tool["papers"])==roles.keys()=={"P019","P074"} and tool["implementation_status"]=="missing","Previous sources differ")
    q=read(ROOT/QUAL)
    train=q["training"]; brain=q["brain"]
    require(train["donors"]==445 and train["weight_rows"]==33 and train["covariance_cells"]==445 and
            train["max_independent_covariance_difference"]<1e-12 and len(train["byte_identical_original_outputs"])==4,
            "Incomplete training qualification")
    require(brain.get("models")==94 and brain["database_rows"]>=brain["published_gene_model_pairs"]==211098 and
            brain["native_decisions_match_independent_R_both_modes"] and brain["max_absolute_BH_q_difference"]<1e-12,
            "Incomplete original brain model comparison")
    totals_by_selection = brain["selection_totals"]
    require(brain["database_rows"] == 1101534 and totals_by_selection["native"] == 219410 and
            totals_by_selection["shared"] == 211080 and totals_by_selection["native_only"] == 8330 and
            totals_by_selection["publication_only"] == 18 and len(brain["figure_1b_comparison"]) == 6 and
            sum(brain["Class-OPC_native_only_with_zero_published_rows"].values()) == 8250,
            "Incomplete publication discrepancy accounting")
    require(q["valve"]["reported_TWAS_rows"]==192 and q["valve"]["also_colocalized_PPH4_gt_0.75"]==66,
            "Original valve table differs")
    pins=read(ROOT/(DIR+"REFERENCE-GCS.json"))
    require(len(pins)==12 and {"snTIMs.zip","study-comparisons.tar.gz","brain-tables.zip","brain-figures.zip",
            "brain-supplement.pdf","valve-tables.xlsx"}.issubset(pins)
            and all(v["full_generation_readback"] and len(v["sha256"])==64 and v["generation"].isdigit() for v in pins.values()),
            "Missing verified GCS reference")
    rendered={}
    for paper in papers:
        pid=paper["paper_id"]
        if pid not in roles:continue
        record=roles[pid]
        use=next(u for u in paper["tools"] if u["tool_id"]=="predictdb")
        saved=next(u for u in ledger["reviews"] if u["tool_id"]=="predictdb" and u["pmcid"]==paper["pmcid"])
        anchor=next(a for a in record["named_paragraphs"] if a["paragraph_sha256"]==use["evidence_paragraph_sha256"])
        require(saved["evidence_paragraph_sha256"]==anchor["paragraph_sha256"],"Anchor drift")
        qualification=dict(tool["paper_role_qualification"][pid],use_summary=record["use_summary"],
                           remaining_scope=record["scope"],implementation_available=True,integration_family="predictdb",
                           current_qualification=QUAL,named_contexts=record["named_paragraphs"],
                           historical_analysis_status=("Evaluated the 94 deposited models. Original individual-level training remains open." if pid=="P019"
                                                       else "Verified the published TWAS and colocalization counts. Original donor-level retraining requires approved access."))
        for dest in (saved,use):
            dest.update(use_summary=record["use_summary"],implementation_scope_note=record["scope"],source_role_qualification=qualification)
        tool["paper_role_qualification"][pid]=qualification
        rendered[pid]=dict(record,primary=anchor)
    definition.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=SCOPE)
    tool.update(definition,implementation_status=definition["current_coverage"],implementation_source=ENTRY,implementation_scope=SCOPE,
                source_roles_reviewed=2,current_documentation="docs/predictdb.md",current_qualification=QUAL,
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_upstream_family_credit=1,new_native_family_credit=0,validation_note="Independent original trainer, covariance and SQLite checks, and complete deposited brain-model reconciliation.")
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,predictdb_qualification=QUAL,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=265,native=53,upstream=212,including_existing_adapters=265+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog accounting differs")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("PredictDB training and brain-model selection",
            "250 papers · 265 validated tool families (53 native, 212 upstream) · 2,630 reviewed observations · 182 pending observations · 196 missing labels",
            SCOPE,ACTION,"predictdb.md","predictdb-notice","chimerax-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,rendered)],None,notice))
    update_checksums(before,after)
    return before,after

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--apply",action="store_true")
    args=p.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
