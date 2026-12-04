"""Qualify the native indexed VCF operation for the P106 Seqminer2 benchmark role."""
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

import seqminer_study_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import update_checksums
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "99d43c716e2d9b8cae003f14e72ae5942d6458ea"
DIR = "docs/literature/seqminer2/"
QUAL, REGISTRY = DIR + "QUALIFICATION.json", DIR + "REGISTRY.json"
ENTRY = "src/main/java/org/jlinalg/cli/Seqminer2Cli.java"
SCOPE = "Native indexed VCF range extraction for biallelic hard calls, validated against seqminer 9.7."
ACTION = "Confirm the VCF assembly and index, inspect duplicate positions and convert the -9 missing code before downstream statistics. The study did not specify its input format or software version."


def totals():
    return dict(prior.totals(),scoped_families=256,native=51,missing_labels=199)


def transition(cache):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(), "Previous catalog differs")
    roles = read(ROOT/prior.SOURCE)["roles"]
    prior.verify_citations(cache,papers,roles)
    q = read(ROOT/QUAL)
    require(q["runtime"]["version"]=="9.7" and
            [(q[n]["variants"],q[n]["samples"]) for n in ("TTN","MSH6")]==[(2807,2504),(122,2504)] and
            all(q[n]["exact_positions_sample_order_and_hard_calls"] and q[n]["exact_alleles"]
                and q[n]["cells"]==q[n]["variants"]*q[n]["samples"]
                for n in ("TTN","MSH6","single","deletion","empty","missing_and_repeated")) and
            q["single"]["variants"]==1 and q["empty"]["variants"]==0 and
            q["missing_and_repeated"]["missing"]==3 and
            q["controls"]==dict(multiallelic=2,dosage_only=2,missing_index=3),"Genotype comparison differs")
    definition = next(t for t in registry if t["id"]=="seqminer2")
    tool = next(t for t in tools if t["id"]=="seqminer2")
    require(tool["implementation_status"]==definition["current_coverage"]=="missing", "Previous Seqminer2 credit differs")
    definition.update(current_coverage="native-subset-validated",existing_source=ENTRY,coverage_note=SCOPE)
    tool.update(definition,implementation_status=definition["current_coverage"],implementation_source=ENTRY,
                implementation_scope=SCOPE,current_documentation="docs/seqminer2.md",current_qualification=QUAL,
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_native_family_credit=1,new_upstream_family_credit=0,
                validation_note="All public TTN and MSH6 hard calls, allele rows and sample IDs compared with the original R reader.")
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(seqminer2_genotype_qualification=QUAL,current_effective_registry=REGISTRY,implementation_status_counts=dict(statuses))
    summary["integration_family_counts"].update(scoped=256,native=51,upstream=205,including_existing_adapters=256+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Published counts differ")
    after = {n:encode(v) for n,v in zip([META[1],META[2],REGISTRY],[tools,summary,registry])}
    role=roles["seqminer2"]["P106"]
    notice=("Seqminer2 genotype preprocessing for the Meta-SAIGE benchmark",
            "250 papers · 256 validated tool families (51 native, 205 upstream) · 2,606 reviewed observations · 190 pending observations · 199 missing labels",
            SCOPE,ACTION,"seqminer2.md","seqminer2-genotype-notice","seqminer-study-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,{"P106":dict(role,primary=role["named_paragraphs"][0])})],None,notice))
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
