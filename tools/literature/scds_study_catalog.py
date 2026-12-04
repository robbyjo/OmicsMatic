"""Publish the scds per-sample doublet screening workflows against the frozen 250-paper cohort."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import great_study_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "e93c2283d5c87ee3985135fc0da82b612b95d1e8"
DIR = "docs/literature/scds-studies/"
QUAL, REGISTRY, SOURCE = (DIR + n + ".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/ScdsCli.java"
GUIDE = "scds-studies.md"
NOTE = "Per-sample scds doublet detection with native Java CXDS scoring and an original 1.18.0 runtime for boosted scores, hybrid scores and estimated calls."
ACTION = "Run each capture independently. Choose an explicit calling mode and supply the pinned R runtime for boosting or estimated thresholds. Exact study cutoffs and cross-caller decisions remain unspecified."
ROLES = {
    "P123": (46, "Sample-wise putative doublet removal in PBMC single-cell RNA sequencing",
             "After alignment, ambient-RNA processing and sample-level QC, the authors removed putative doublets using Scrublet 0.2.3 and scds 1.18.0 independently for each sample.",
             "The paper does not report its scds scoring mode, cutoff or how Scrublet and scds calls were combined. The workflow returns named scores and a user-selected scds decision per capture."),
    "P225": (9, "Sample-wise quality control of postmortem human brain nuclei",
             "The authors used SoupX for ambient RNA and scds during per-sample doublet filtering. They also filtered extreme library sizes and feature counts and nuclei with more than 10% mitochondrial reads.",
             "scds supplies doublet scores or calls. Library size, feature count and mitochondrial filtering are separate measurements. The authors do not identify the scds version, method, cutoff or exact retained barcode lists.")
}
NAMED = {"P123": [46], "P225": [9]}
RELATED = {"P123": [], "P225": []}


def totals():
    return dict(prior.totals(), upstream=199, scoped_families=248, missing_labels=205, reviewed_uses=2581, pending_uses=214)


def census(papers, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    result = {}
    for p in papers:
        raw = gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == p["xml_sha256"], "Full text changed")
        pid = p["paper_id"]
        named, related = [], []
        for row in paragraphs(ET.fromstring(raw)):
            match = re.search(r"\bscds\b", row["match_text"], re.I)
            index = row["paragraph_index"]
            if not match and index not in RELATED.get(pid, []):
                continue
            anchor = dict(section=row["section"], paragraph_index=index,
                          paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest())
            if match:
                anchor["matched_text"] = match[0]
                named.append(anchor)
            else:
                related.append(anchor)
        if not named:
            continue
        require([a["paragraph_index"] for a in named] == NAMED.get(pid), "Unexpected named contexts in " + pid)
        require([a["paragraph_index"] for a in related] == RELATED[pid], "Unexpected adjacent methods in " + pid)
        primary, role, usage, scope = ROLES[pid]
        result[pid] = dict(pmcid=p["pmcid"], doi=p["doi"], xml_sha256=p["xml_sha256"], role=role,
                           primary=next(a for a in named if a["paragraph_index"] == primary),
                           named_paragraphs=named, related_paragraphs=related, use_summary=usage, scope=scope)
    require(result.keys() == ROLES.keys(), "Study contexts differ")
    return dict(checked_papers=len(papers), roles={"scds":result})


def transition(cache=None):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(),"Previous catalog differs")
    source = census(papers,cache) if cache else read(ROOT/SOURCE)
    group = source["roles"]["scds"]
    q = read(ROOT/QUAL)
    for sample,n in [("chcl",2000),("pbmc-1A-dm",3298),("nuc-MULTI",5578)]:
        sample_result = q[sample]
        require(sample_result["cells"] == n and sum(sample_result["labels"].values()) == n, "Incomplete public sample")
        require({"default","native"} <= sample_result["comparisons"].keys(), "Missing hybrid or native scores")
        for comparison in sample_result["comparisons"].values():
            require(0 <= comparison["experimental_label_auroc"] <= 1 and
                    max(comparison["maximum_absolute_score_difference"].values()) < 1e-5,
                    "Incomplete comparison with original scds")
        require(sample_result["comparisons"]["default"]["called_doublets"] > 0, "Missing estimated calls")
    require({"cutoff","cx-est","fixed"} <= q["chcl"]["comparisons"].keys(), "Missing nondefault comparisons")
    require(q["controls"]=={"original_warning_prominent":True,"missing_runtime_exit":3,"invalid_input_exit":2},
            "Missing warning and failed-run comparisons")
    reference = read(ROOT/DIR/"REFERENCE-GCS.json")
    require(reference["bundle"]["full_generation_readback"] and len(reference["bundle"]["members"]) == 3,
            "Public benchmark recovery missing")
    provider = next(t for t in registry if t["id"]=="scds")
    tool = next(t for t in tools if t["id"]=="scds")
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and set(tool["papers"])==group.keys(),
            "Prior family coverage differs")
    provider.update(current_coverage="upstream-adapter-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                validation_note="Compared per-barcode native scores and original boosted/hybrid calls with independent scds runs across three experimentally labelled captures. The published study cohorts require controlled access.",
                current_qualification=QUAL,current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,new_native_family_credit=0,new_upstream_family_credit=1)
    reviews = {(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:
            continue
        role = group[p["paper_id"]]
        use = next(u for u in p["tools"] if u["tool_id"]=="scds")
        key=(p["pmcid"],"scds")
        anchor=role["primary"]
        fields=dict(analysis_role=role["role"],use_summary=role["use_summary"],implementation_scope_note=role["scope"],
                    evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_paragraph_index=anchor["paragraph_index"],
                    evidence_section=anchor["section"],matched_text=anchor["matched_text"],version_reported_near_name="1.18.0" if p["paper_id"]=="P123" else None,
                    source_role_qualification=dict(record=SOURCE,attribution="study methods"))
        if key in reviews:
            require(reviews[key]["evidence_paragraph_sha256"]==anchor["paragraph_sha256"],"Existing anchor differs")
            reviews[key].update(fields)
        else:
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="scds",**fields))
        use.update(fields,review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                   evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,scds_study_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=248,native=49,upstream=199,including_existing_adapters=248+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts = "250 papers · 248 validated tool families (49 native, 199 upstream) · 2,581 reviewed observations · 214 pending observations · 205 missing labels"
    notice = ("scds doublet screening in blood cells and brain nuclei",counts,NOTE,ACTION,GUIDE,
              "scds-study-notice","great-study-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,[(tool,group)],None,notice))
    sums = checksums(before[SUMS])
    for name, data in after.items():
        if name.startswith(DATA+"/"):
            sums[Path(name).name] = hashlib.sha256(data).hexdigest()
    eol = "\r\n" if before[SUMS].count(b"\r\n")==before[SUMS].count(b"\n") else "\n"
    after[SUMS] = "".join(h+"  "+n+eol for n,h in sorted(sums.items())).encode()
    return before,after


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path)
    parser.add_argument("--apply",action="store_true")
    args=parser.parse_args()
    require(not args.apply or args.xml_cache,"Applying the review requires the frozen XML")
    before,after=transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
