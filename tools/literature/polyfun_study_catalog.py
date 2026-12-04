"""Replay PolyFun role review and validation for two human GWAS papers."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import tradeseq_study_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "15f167e5b0469b1f9ec5ececc70df2cfcac74c70"
DIR = "docs/literature/polyfun-studies/"
SOURCE, QUAL, REGISTRY = (DIR + n + ".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
GUIDE = "polyfun.md"
ENTRY = "src/main/java/org/jlinalg/cli/PolyfunCli.java"
SCOPE = "Native lookup of the dated PolyFun priors and original 22-chromosome calibration and SuSiE 0.11.92 fine-mapping."
ACTION = "Use aligned Z-scores for fine-mapping. Exact cohort LD and the reported CRC PolyFun edition remain unresolved. Six deposited credible-set assignments fall below the stated individual PIP threshold."


def totals():
    return dict(prior.totals(), reviewed_uses=2602, pending_uses=192, scoped_families=253, upstream=204, missing_labels=200)


def transition(cache):
    before = {n: subprocess.check_output(["git","cat-file","blob",BASE + ":" + n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(), "Previous tool counts differ")
    source = read(ROOT/SOURCE)
    verify_roles(papers,cache,source,patterns={"polyfun":re.compile(r"\bpolyfun\b",re.I)})
    roles = source["roles"]["polyfun"]
    q = read(ROOT/QUAL)
    require(q["reference_variants"] == 19476620 and all(v["float32_priors_equal"] and v["ordered_variants_equal"]
            for name, v in q["lookup"].items() if name.startswith("package-")), "Full-reference lookup differs")
    require(q["lookup"]["package-extract"]["rows"] == 19949 and q["lookup"]["package-dcm"]["rows"] == 75
            and q["lookup"]["control"]["signed_finemap_input_equal_after_alignment"], "Study or orientation check differs")
    require(q["calibration"]["identical_output_tables"] == 176 and q["calibration"]["estimated_prior_rows"] == 182454
            and q["calibration"]["chromosomes"] == 22, "Chromosome calibration comparison differs")
    require(q["finemap"]["gold_pips_equal"] and q["finemap"]["gold_set_assignments_equal"] and
            q["finemap"]["identical_direct_columns"] == 14 and q["finemap"]["susieR"] == "0.11.92", "Fine-mapping differs")
    require(q["paper_tables"]["P169"]["assigned_pip_at_or_below_0_001"] == 6 and
            q["paper_tables"]["P090"]["table_rows"] == 83, "Deposited study tables differ")
    require(q["controls"] == {"strict-missing-variant": 2, "missing-reference": 3, "missing-python": 3}, "Failure controls differ")
    provider = next(t for t in registry if t["id"] == "polyfun")
    tool = next(t for t in tools if t["id"] == "polyfun")
    require(tool["implementation_status"] == provider["current_coverage"] == "missing" and roles.keys() == set(tool["papers"]),
            "Previous PolyFun coverage differs")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=SCOPE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,implementation_scope=SCOPE,
                current_documentation="docs/"+GUIDE,current_qualification=QUAL,source_role_qualification=SOURCE,
                source_roles_reviewed=len(roles),validation_note="Dated global prior lookup, all 176 calibration tables, original and published fine-mapping results, and two deposited GWAS supplements.",
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_upstream_family_credit=1,new_native_family_credit=0)
    rendered=review_uses(papers,ledger,"polyfun",roles,SOURCE)
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,polyfun_study_qualification=QUAL,
                   implementation_status_counts=dict(statuses),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=253,native=49,upstream=204,including_existing_adapters=253+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry) == totals(),"Published tool counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("PolyFun priors and fine-mapping for human GWAS",
            "250 papers · 253 validated tool families (49 native, 204 upstream) · 2,602 reviewed observations · 192 pending observations · 200 missing labels",
            SCOPE,ACTION,GUIDE,"polyfun-study-notice","tradeseq-study-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,rendered)],None,notice))
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
