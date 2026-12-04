"""Rebuild the catalog publication for short-read alignment in two human-genetics papers."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import guppy_study_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "2d20aa019a3547c511a999b7af4474207e62644d"
DIR = "docs/literature/strobealign-studies/"
SOURCE, QUAL, REGISTRY = (DIR + n + ".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
GUIDE = "strobealign.md"
ENTRY = "src/main/java/org/jlinalg/cli/StrobealignCli.java"
SCOPE = "Original Strobealign 0.11.0 and 0.13.0 short-read alignment, with separate Locityper background and target mapping profiles and native SAM flag counts."
ACTION = "Use already-recruited reads for the Locityper profiles. Supply the study-matched executable, panel and mean read length. A missing or mismatched mapper skips analysis."


def totals():
    return dict(prior.totals(), reviewed_uses=2597, pending_uses=198, scoped_families=250, upstream=201, missing_labels=203)


def transition(cache):
    before = {n: subprocess.check_output(["git","cat-file","blob",BASE + ":" + n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(), "Previous tool counts differ")
    source = read(ROOT/SOURCE)
    verify_roles(papers,cache,source,patterns={"strobealign":re.compile(r"\bstrobealign\b",re.I)})
    roles = source["roles"]["strobealign"]
    q = read(ROOT/QUAL)
    require(q["all_alignment_lines_matched"] and q["flagstat_compared"] and q["missing_runtime_exit"] == 3
            and q["wrong_version_exit"] == 3 and len(q["comparisons"]) == 8, "Missing mapping comparisons")
    require(q["controls"] == {"unmapped_sam_records":{"standard":1,"locityper-background":0},
                              "zero_mapping_warning":True,"invalid_pair_exit":2}, "Missing zero-map and failure controls")
    for version in ("0.11.0","0.13.0"):
        for locus in ("MUC5AC","MUC5B"):
            case = q["comparisons"][version+"-"+locus]
            require(case["primary mapped"] > 0 and case["secondary"] > 0 and case["paired in sequencing"] == 0,
                    "Missing independently mapped human read ends")
        require(q["comparisons"][version+"-background"]["properly paired"] > 0, "Missing paired background mapping")
    provider = next(t for t in registry if t["id"] == "strobealign")
    tool = next(t for t in tools if t["id"] == "strobealign")
    require(tool["implementation_status"] == provider["current_coverage"] == "missing" and roles.keys() == set(tool["papers"]),
            "Previous Strobealign coverage differs")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=SCOPE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_source=ENTRY,implementation_scope=SCOPE,
                current_documentation="docs/"+GUIDE,current_qualification=QUAL,source_role_qualification=SOURCE,
                source_roles_reviewed=len(roles),validation_note="Eight public human comparisons against both original binaries and SAMtools flagstat.",
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_upstream_family_credit=1,new_native_family_credit=0)
    rendered=review_uses(papers,ledger,"strobealign",roles,SOURCE)
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,strobealign_study_qualification=QUAL,
                   implementation_status_counts=dict(statuses),reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=250,native=49,upstream=201,including_existing_adapters=250+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry) == totals(),"Published tool counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice=("Strobealign short-read mapping in human mucin and complex-locus studies",
            "250 papers · 250 validated tool families (49 native, 201 upstream) · 2,597 reviewed observations · 198 pending observations · 203 missing labels",
            SCOPE,ACTION,GUIDE,"strobealign-study-notice","guppy-study-notice")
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
