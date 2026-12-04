"""Publish the GREAT peak assignment and region enrichment workflows against the frozen 250-paper cohort."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from collections import Counter
from pathlib import Path

import prscsx_study_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "7e17bc5ee6662c3ddd067189d548cc8b7142776f"
DIR = "docs/literature/great-studies/"
QUAL, REGISTRY, SOURCE = (DIR + n + ".json" for n in ("QUALIFICATION","REGISTRY","SOURCE-ROLES"))
ENTRY = "src/main/java/org/jlinalg/cli/GreatCli.java"
GUIDE = "great-studies.md"
NOTE = "Native GREAT regulatory domains, peak-to-gene assignments and explicit-background region enrichment, with a separate count-table replay for published results."
ACTION = "Use assembly-matched TSS or curated domains and a foreground contained in the exact background BED. The published liver hits imply 254,979 background regions; the full-depth GEO release contains 306,706."
ROLES = {
    "P013": (99, "Mouse ChIP peak assignment to the nearest transcription start site",
             "The study assigned mouse ChIP peaks to genes with GREAT's mm9 single-nearest-gene rule and a 1,000-kb cap. The authors intersected the resulting target gene identifiers with differential expression lists.",
             "The original paper leaves its GREAT release and curation settings unspecified. Computational gene domains were compared against original GREAT, and region assignment was checked on a cited mm9 ChIP peak set. The deposited signal tracks do not establish the exact summit-to-DEG result."),
    "P187": (16, "GO Biological Process enrichment of liver cell-type marker peaks",
             "The authors tested marker peaks for functional enrichment using GREAT, the GO Biological Process ontology and all merged cell-type peaks as background. The marker analysis used downsampled hepatocyte data.",
             "All 100 published raw probabilities were reproduced from the reported term counts and inferred background size. Table S3 contains selected terms only. The GEO full-depth universe differs from the background implicit in the table; the exact downsampled region membership and full ontology correction remain unverified.")
}
NAMED = {"P013": [99,104,106], "P187": [16]}
RELATED = {"P013": [], "P187": [15]}


def totals():
    return dict(prior.totals(), native=49, scoped_families=247, missing_labels=206, reviewed_uses=2580, pending_uses=215)


def census(papers, cache):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    result = {}
    for p in papers:
        raw = gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == p["xml_sha256"], "Full text changed")
        pid = p["paper_id"]
        named, related = [], []
        for row in paragraphs(ET.fromstring(raw)):
            match = re.search(r"\bGREAT\b", row["match_text"])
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
    return dict(checked_papers=len(papers), roles={"great":result})


def transition(cache=None):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(),"Previous catalog differs")
    source = census(papers,cache) if cache else read(ROOT/SOURCE)
    group = source["roles"]["great"]
    q = read(ROOT/QUAL)
    for assembly, n in [("mm9",19996),("hg38",18777)]:
        for rule in ("oneClosest","twoClosest","basalPlusExtension"):
            require(q[assembly+"-"+rule]["domains"] == n, "Original GREAT domain comparison differs")
    require(q["mouse"]["peaks"] == 104509 and q["liver"]["matched_nk_t_markers"] == 239 and
            q["liver"]["full_depth_regions"] == 306706 and q["liver"]["compared_terms"] == 5343 and
            q["liver"]["all_bedtools_counts_and_r_probabilities_agree"], "Missing coordinate-based qualification")
    require(q["paper"]["rows"]==100 and len(q["paper"]["groups"])==5 and q["paper"]["inferred_background"]==254979
            and max(q["paper"]["maximum_relative_difference_from_printed"].values())<5e-6, "Study replay differs")
    reference = read(ROOT/DIR/"REFERENCE-GCS.json")
    require(reference["bundle"]["full_generation_readback"] and len(reference["bundle"]["members"]) == 11,
            "Public reference verification missing")
    provider = next(t for t in registry if t["id"]=="great")
    tool = next(t for t in tools if t["id"]=="great")
    require(tool["implementation_status"]==provider["current_coverage"]=="missing" and set(tool["papers"])==group.keys(),
            "Prior family coverage differs")
    provider.update(current_coverage="native-subset-validated",coverage_note=NOTE,existing_source=ENTRY)
    tool.update(provider,implementation_status=provider["current_coverage"],implementation_scope=NOTE,implementation_source=ENTRY,
                validation_note="All six assembly/rule domain files matched original GREAT. Independent BEDTools and R checks covered mouse assignments and all terms in the human full-depth sensitivity analysis. Replayed the 100 reported liver raw p-values from counts.",
                current_qualification=QUAL,current_documentation="docs/"+GUIDE,source_role_qualification=SOURCE,
                public_CLI_available=True,global_CLI_dispatch_available=True,new_scoped_integration_credit=1,new_native_family_credit=1,new_upstream_family_credit=0)
    reviews = {(r["pmcid"],r["tool_id"]):r for r in ledger["reviews"]}
    for p in papers:
        if p["paper_id"] not in group:
            continue
        role = group[p["paper_id"]]
        use = next(u for u in p["tools"] if u["tool_id"]=="great")
        key=(p["pmcid"],"great")
        anchor=role["primary"]
        fields=dict(analysis_role=role["role"],use_summary=role["use_summary"],implementation_scope_note=role["scope"],
                    evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_paragraph_index=anchor["paragraph_index"],
                    evidence_section=anchor["section"],matched_text=anchor["matched_text"],version_reported_near_name=None,
                    source_role_qualification=dict(record=SOURCE,attribution="study methods"))
        if key in reviews:
            require(reviews[key]["evidence_paragraph_sha256"]==anchor["paragraph_sha256"],"Existing anchor differs")
            reviews[key].update(fields)
        else:
            ledger["reviews"].append(dict(pmcid=p["pmcid"],doi=p["doi"],tool_id="great",**fields))
        use.update(fields,review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                   evidence_selection="individually-reviewed-complete-named-context-census",extraction_score=None)
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,great_study_qualification=QUAL,implementation_status_counts=dict(statuses),
                   reviewed_tool_uses=len(ledger["reviews"]),pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=247,native=49,upstream=198,including_existing_adapters=247+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(),"Updated catalog differs")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY,SOURCE],[papers,tools,summary,ledger,registry,source])}
    counts = "250 papers · 247 validated tool families (49 native, 198 upstream) · 2,580 reviewed observations · 215 pending observations · 206 missing labels"
    notice = ("GREAT gene assignments and region enrichment in mouse ChIP and human liver",counts,NOTE,ACTION,GUIDE,
              "great-study-notice","prscsx-study-notice")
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
