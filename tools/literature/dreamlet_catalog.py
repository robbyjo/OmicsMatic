"""Publish dreamlet's source-qualified operations for the five previously reviewed studies."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import variancepartition_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "9edfe1163f6edbde92af104c048d806b1ea8e637"
DIR = "docs/literature/dreamlet/"
QUAL, REGISTRY = DIR+"QUALIFICATION.json", DIR+"REGISTRY.json"
ENTRY = "src/main/java/org/jlinalg/cli/DreamletCli.java"
SCOPE = ("Sample-by-cell-type count aggregation, precision-weighted differential models, Pearson residuals, "
         "variance fractions and native fixed-effect meta-analysis of study coefficients.")
ACTION = ("Preserve donor and biopsy identities, examine assay-level model warnings, and keep one contrast per meta-analysis. "
          "The public cortical summary contains pooled effects. Reproducing the original three-bank fit requires bank-level inputs.")


def totals():
    return dict(prior.totals(), scoped_families=261, upstream=210, missing_labels=200)


def transition(cache):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(), "Previous catalog differs")
    source = read(ROOT/prior.SOURCE)
    verify_roles(papers,cache,source,patterns={k:re.compile(r"\b"+k+r"\b",re.I) for k in ("variancepartition","dreamlet","crumblr")})
    qual = read(ROOT/QUAL)
    require(set(qual["runtime_versions"])=={"0.99.6","1.1.17","1.4.1"}, "Historical runtime evidence is incomplete")
    require(qual["native_meta"]["groups"]==320 and qual["native_meta"]["max_absolute_p_difference"]<1e-10,
            "Native fixed-effect comparison differs")
    require(qual["native_pseudobulk"]["compared_count_sums"]==25340 and qual["native_pseudobulk"]["different"]==0,
            "Native sample-by-population count comparison differs")
    require(qual["pearson_residuals"]["values"]>0 and qual["pearson_residuals"]["identical"],"Residual comparison differs")
    require(all(c["rows"]>0 and c["identical"] for c in qual["model_tables"].values()),"A model table differs")
    refs=read(ROOT/(DIR+"REFERENCE-GCS.json"))
    require(len(refs)==10 and all(v["full_generation_readback"] and v["bytes"]>0 and v["generation"].isdigit()
                and len(v["sha256"])==64 for v in refs.values()),"Reference recovery is incomplete")
    roles=source["roles"]["dreamlet"]
    tool=next(t for t in tools if t["id"]=="dreamlet")
    definition=next(d for d in registry if d["id"]=="dreamlet")
    require(set(roles)==set(tool["papers"])=={"P019","P021","P024","P092","P104"} and tool["implementation_status"]=="missing",
            "Unexpected paper roles or implementation state")
    definition.update(current_coverage="upstream-adapter-validated",existing_source=ENTRY,coverage_note=SCOPE)
    tool.update(definition,implementation_status=definition["current_coverage"],implementation_source=ENTRY,
                implementation_scope=SCOPE,current_documentation="docs/dreamlet.md",current_qualification=QUAL,
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_upstream_family_credit=1,validation_note="Source comparisons on human accessibility counts, PBMC counts and cortical summary estimates.")
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,dreamlet_qualification=QUAL,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=261,native=51,upstream=210,including_existing_adapters=261+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog accounting differs")
    after={n:encode(v) for n,v in zip([META[1],META[2],REGISTRY],[tools,summary,registry])}
    groups=[(tool,{pid:dict(r,primary=r["named_paragraphs"][0]) for pid,r in roles.items()})]
    notice=("Dreamlet single-cell and multi-study models",
            "250 papers · 261 validated tool families (51 native, 210 upstream) · 2,625 reviewed observations · 186 pending observations · 200 missing labels",
            SCOPE,ACTION,"dreamlet.md","dreamlet-notice","variancepartition-notice")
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
