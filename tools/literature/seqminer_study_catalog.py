"""Rebuild the seqMINER mouse coordinate and Seqminer2 genotype-reader catalog entries."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import metastaar_study_catalog as prior
from catalog_count_invariants import validate
from collect_omics_review import paragraphs, words
from illumina_study_catalog import review_uses, update_checksums
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs
from catalog_fixed_cohort import verify_fixed_cohort

ROOT, META, DATA, SUMS = prior.ROOT, prior.META, prior.DATA, prior.SUMS
BASE = "cc54c5f680932013c8f823fe4460aec7c98567ea"
DIR = "docs/literature/seqminer-studies/"
SOURCE, QUAL, REGISTRY = (DIR + n + ".json" for n in ("SOURCE-ROLES","QUALIFICATION","REGISTRY"))
ENTRY = "src/main/java/org/jlinalg/cli/SeqMinerTssCli.java"
GUIDE = "seqminer-tss.md"
NAME = {"seqminer-tss":"seqMINER", "seqminer2":"Seqminer2"}
PATTERN = re.compile(r"\bseqminer2?\b", re.I)


def totals():
    return dict(prior.totals(), named_labels=476, provider_definitions=515, observations=2796,
                reviewed_uses=2606, scoped_families=255, native=50, missing_labels=200)


def verify_citations(cache, papers, roles):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    observed = set()
    for p in papers:
        raw = gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == p["xml_sha256"], "Full text changed in " + p["paper_id"])
        root = ET.fromstring(raw)
        for a in paragraphs(root):
            match = PATTERN.search(a["match_text"])
            if not match:
                continue
            locations = [tag for tag in root.find("body").iter("p") if words(tag) == a["text"]]
            require(len(locations) == 1, "Ambiguous paragraph")
            cited = {x.get("rid") for x in locations[0].iter("xref") if x.get("ref-type") == "bibr"}
            candidates = [(tid,v[p["paper_id"]]) for tid,v in roles.items() if p["paper_id"] in v]
            eligible = [(t,v) for t,v in candidates if v["reference_id"] in cited]
            require(len(eligible) == 1, "Unassigned or ambiguous seqminer mention in " + p["paper_id"])
            tid, v = eligible[0]
            reference = next(r for r in root.iter("ref") if r.get("id") == v["reference_id"])
            require(v["software_doi"] in words(reference) and all(p[k]==v[k] for k in ("pmcid","doi","xml_sha256")),
                    "Software or article citation changed")
            anchor = dict(paragraph_index=a["paragraph_index"],section=a["section"],
                          paragraph_sha256=hashlib.sha256(a["text"].encode()).hexdigest(),matched_text=match[0])
            require(anchor in v["named_paragraphs"], "Unreviewed named context")
            observed.add((tid,p["paper_id"],a["paragraph_index"]))
    expected = {(t,p,a["paragraph_index"]) for t,rr in roles.items() for p,r in rr.items() for a in r["named_paragraphs"]}
    require(observed == expected, "Missing reviewed context")


def transition(cache):
    before = {n:subprocess.check_output(["git","cat-file","blob",BASE+":"+n],cwd=ROOT)
              for n in [*META,SUMS,prior.REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3],META[7],prior.REGISTRY]]
    require(validate(papers,tools,summary,ledger,registry) == prior.totals(), "Base catalog differs")
    roles = read(ROOT/SOURCE)["roles"]
    verify_citations(cache,papers,roles)
    q = read(ROOT/QUAL)
    require(q["reference"]["records"] == q["reference"]["zero_width"] == 30392 and
            q["reference_transcripts"]["bed_records"] == 30392 and q["bad_input_exit"] == 2 and
            q["GSE98124_ensembl_ids"]["unmatched_input_rows"] == 40914 and
            q["GSE171127_gene_symbols"]["matched_input_rows"] > 18000 and
            all(v["exact_bed_mapping_and_unmatched"] for v in q.values() if isinstance(v,dict) and "input_rows" in v),
            "Independent coordinate comparison differs")
    groups = []
    for tid, rr in roles.items():
        native = tid == "seqminer-tss"
        status = "native-subset-validated" if native else "missing"
        pid, role = next(iter(rr.items()))
        entry = ENTRY if native else None
        # Scoped inline flags keep the original mixed-case resource label distinct
        # in the collector, which otherwise compiles all patterns case-insensitively.
        pattern = r"\b(?-i:seqMINER)\b" if native else r"\b(?:seqminer2|(?-i:seqminer))\b"
        definition = dict(id=tid,name=NAME[tid],pattern=pattern,role=role["role"],current_coverage=status,
                          existing_source=entry,coverage_note=role["scope"])
        require(all(t["id"]!=tid for t in registry+tools), "Duplicate tool")
        registry.append(definition)
        tool = dict(definition,paper_count=len(rr),papers=list(rr),implementation_status=status,implementation_source=entry,
                    implementation_scope=role["scope"],current_documentation="docs/"+GUIDE,source_roles_reviewed=len(rr),
                    source_role_qualification=SOURCE,public_CLI_available=native,global_CLI_dispatch_available=native,
                    new_scoped_integration_credit=int(native),new_native_family_credit=int(native),new_upstream_family_credit=0)
        if native:
            tool.update(current_qualification=QUAL,validation_note="Exact BED, source mapping and unmatched rows against an independent R join.")
        tools.append(tool)
        paper = next(p for p in papers if p["paper_id"]==pid)
        anchor = role["named_paragraphs"][0]
        paper["tools"].append(dict(tool_id=tid,tool=NAME[tid],usage_context="analysis-method-description",
                                   evidence_paragraph_sha256=anchor["paragraph_sha256"],evidence_locator=paper["fulltext_url"]+" (section: "+anchor["section"]+")"))
        groups.append((tool,review_uses(papers,ledger,tid,rr,SOURCE)))
    statuses = Counter(t["implementation_status"] for t in tools)
    summary.update(current_effective_registry=REGISTRY,seqminer_tss_qualification=QUAL,
                   implementation_status_counts=dict(statuses),distinct_named_tools=len(tools),
                   paper_tool_observations=sum(len(p["tools"]) for p in papers),reviewed_tool_uses=len(ledger["reviews"]))
    summary["integration_family_counts"].update(scoped=255,native=50,upstream=205,including_existing_adapters=255+statuses["existing-adapter"])
    require(validate(papers,tools,summary,ledger,registry)==totals(), "Catalog counts differ")
    after = {n:encode(v) for n,v in zip([*META[:3],META[7],REGISTRY],[papers,tools,summary,ledger,registry])}
    notice = ("seqMINER mouse transcription-start coordinates and Seqminer2 genotype preprocessing",
              "250 papers · 255 validated tool families (50 native, 205 upstream) · 2,606 reviewed observations · 190 pending observations · 200 missing labels",
              "P013 used a historical mm9 coordinate list. P106 cited a separate genotype reader for a rare-variant benchmark.",
              "Supply exact gene symbols or RefSeq transcript identifiers for the mouse lookup. The Seqminer2 genotype integration is pending.",
              GUIDE,"seqminer-study-notice","metastaar-study-notice")
    after.update(publish_review_views(before,META,papers,tools,summary,groups,None,notice))
    update_checksums(before,after)
    return before,after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--apply",action="store_true")
    args = parser.parse_args()
    before,after = transition(args.xml_cache)
    update_outputs(ROOT,DATA,SUMS,before,after,args.apply)
    print(json.dumps(totals(),indent=2))
