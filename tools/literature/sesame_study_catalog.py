"""Replay mouse methylation-array tool attribution and remove the sesame oil false match."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess

import strobealign_study_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "7d2d9d21061ca1a503a8b34b2f627804c68e1e5a"
DIR = "docs/literature/sesame-studies/"
SOURCE, QUAL, REGISTRY = (DIR + n + ".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY = "src/main/java/org/jlinalg/cli/SesameArrayCli.java"
GUIDE = "sesame-array.md"
SCOPE = "Original SeSAMe 1.12.9 MM285 quality metrics and normalized methylation, explicit three-metric sample QC, and mouse segmentation with user-specified normal controls."
ACTION = "Use the matching annotation bundle. Choose a probe-success definition for sample QC and supply matched controls for copy-number analysis. The authors did not publish their complete control groups or modified segmentation code."
RAW_REGISTRY = "tools/literature/tool-registry.json"
PATTERN = r"(?<![A-Za-z0-9_])(?:SeSAMe|sesame)(?![A-Za-z0-9_])(?!\s+oil\b)"


def totals():
    return dict(prior.totals(),observations=2794,reviewed_uses=2598,pending_uses=196,
                scoped_families=251,upstream=202,missing_labels=202)


def transition(cache):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY,RAW_REGISTRY]}
    papers,tools,summary,ledger,registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry)==prior.totals(),"Previous catalog differs")
    source = read(ROOT/SOURCE)
    verify_roles(papers,cache,source,patterns={"sesame":re.compile(r"\bsesame\b",re.I)})
    cases=source["roles"]["sesame"]
    require(set(cases)=={"P086","P189"} and cases["P189"]["reason"].startswith("Sesame oil"),"Excluded context differs")
    positive={"P086":cases["P086"]}
    q=read(ROOT/QUAL)
    require(len(q["arrays"])==4 and all(v["probes"]==297415 and v["missing_disagreements"]==0 and
            v["max_abs_difference"]<1e-14 and v["direct_qc_and_beta_identical"] for v in q["arrays"].values()),
            "Original QC or author matrix comparison differs")
    require(q["cn"]["all_components_identical"] and q["cn"]["bins"]==7999 and q["cn"]["segments"]==33 and
            q["controls"]=={"missing_reference_exit":3,"missing_rscript_exit":3,"wrong_package_exit":3,"bad_sheet_exit":2,
                            "all_detection_unassessable":True,"native_decisions_match_R":True},"Reference or controls differ")
    exclusion=next(p for p in papers if p["paper_id"]=="P189")
    removed=[u for u in exclusion["tools"] if u["tool_id"]=="sesame"]
    require(len(removed)==1 and removed[0]["evidence_paragraph_sha256"]==cases["P189"]["named_paragraphs"][0]["paragraph_sha256"],"Wrong exclusion")
    exclusion["tools"].remove(removed[0])
    provider=next(t for t in registry if t["id"]=="sesame")
    tool=next(t for t in tools if t["id"]=="sesame")
    require(tool["papers"]==["P086","P189"] and tool["implementation_status"]=="missing","Inventory differs")
    provider.update(pattern=PATTERN,current_coverage="upstream-adapter-validated",coverage_note=SCOPE,existing_source=ENTRY)
    tool.update(provider,papers=["P086"],paper_count=1,implementation_status=provider["current_coverage"],
                implementation_source=ENTRY,implementation_scope=SCOPE,current_documentation="docs/"+GUIDE,
                current_qualification=QUAL,source_role_qualification=SOURCE,source_roles_reviewed=1,
                validation_note="Direct QC, beta, copy-number and deposited four-array comparisons.",
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,
                new_upstream_family_credit=1,new_native_family_credit=0)
    rendered=review_uses(papers,ledger,"sesame",positive,SOURCE)
    statuses=Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,sesame_study_qualification=QUAL,implementation_status_counts=dict(statuses),
                   paper_tool_observations=2794,reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=2794-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=251,native=49,upstream=202,including_existing_adapters=251+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated counts differ")
    after={n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    old_pattern=next(t["pattern"] for t in json.loads(before[RAW_REGISTRY]) if t["id"]=="sesame")
    old=json.dumps(old_pattern).encode()
    require(before[RAW_REGISTRY].count(old)==1,"Ambiguous extractor pattern")
    after[RAW_REGISTRY]=before[RAW_REGISTRY].replace(old,json.dumps(PATTERN).encode())
    notice=("Mouse methylation-array quality, normalization and copy number",
            "250 papers · 251 validated tool families (49 native, 202 upstream) · 2,598 reviewed observations · 196 pending observations · 202 missing labels",
            SCOPE,ACTION,GUIDE,"sesame-study-notice","strobealign-study-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,rendered)],None,notice))
    after[META[5]],n=re.subn(rb"(?m)^\| SeSAMe \| Methylation-array preprocessing\. \| Material and methods / Experimental animal care and ethics \|\r?\n",b"",after[META[5]])
    require(n==1,"Missing false-use Markdown row")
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
