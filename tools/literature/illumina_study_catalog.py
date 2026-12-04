"""Replay the full-text review of BCL Convert and DRAGEN without granting implementation credit."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import scds_study_catalog as prior
from ascat_catalog import checksums
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, REGISTRY = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.REGISTRY
BASE = "48a403ac3e0e91223d0d774204ee10879535fc64"
SOURCE = "docs/literature/illumina-studies/SOURCE-ROLES.json"
GUIDE = "illumina-study-workflows.md"
PATTERNS = {"bclconvert": re.compile(r"\bBCL[\s_-]*Convert\b", re.I),
            "dragen": re.compile(r"\bDRAGEN\b", re.I)}
SCOPES = {
    "bclconvert": "Three NextSeq studies used BCL Convert for sequencing-index demultiplexing. Vendor execution is skipped pending an eligible instrument run, sample sheet and licensed installation.",
    "dragen": "Four studies report BaseSpace RNA alignment, jointly attributed single-cell preprocessing or germline/trio calling. Vendor execution is skipped pending a compatible licensed platform and inputs.",
}


def totals():
    return dict(prior.totals(), reviewed_uses=2588, pending_uses=207)


def verify_roles(papers, cache, source, patterns=PATTERNS):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    roles = source["roles"]
    require(source["checked_papers"] == len(papers) and roles.keys() == patterns.keys(), "Source census differs")
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Full text differs")
        rows = list(paragraphs(ET.fromstring(raw)))
        for tool_id, pattern in patterns.items():
            anchors = []
            for row in rows:
                match = pattern.search(row["match_text"])
                if match:
                    anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(),
                                        matched_text=match[0]))
            record = roles[tool_id].get(paper["paper_id"], {})
            require(anchors == record.get("named_paragraphs", []), "Named contexts differ in " + paper["paper_id"])
            if anchors:
                require(all(record[k] == paper[k] for k in ("doi", "pmcid", "xml_sha256")), "Paper identity differs")


def review_uses(papers, ledger, tid, roles, source_file):
    old_reviews = {(r["pmcid"], r["tool_id"]) for r in ledger["reviews"]}
    rendered = {}
    for paper in papers:
        pid = paper["paper_id"]
        if pid not in roles:
            continue
        record = roles[pid]
        use = next(u for u in paper["tools"] if u["tool_id"] == tid)
        anchor = next(a for a in record["named_paragraphs"] if a["paragraph_sha256"] == use["evidence_paragraph_sha256"])
        require((paper["pmcid"], tid) not in old_reviews, "Duplicate review")
        fields = dict(analysis_role=record["role"], use_summary=record["use_summary"],
                      implementation_scope_note=record["scope"], evidence_paragraph_sha256=anchor["paragraph_sha256"],
                      evidence_paragraph_index=anchor["paragraph_index"], evidence_section=anchor["section"],
                      matched_text=anchor["matched_text"], version_reported_near_name=record["version_reported"],
                      source_role_qualification=dict(record=source_file, attribution="study methods"))
        ledger["reviews"].append(dict(pmcid=paper["pmcid"], doi=paper["doi"], tool_id=tid, **fields))
        use.update(fields, review_status="individually-reviewed-primary-source-roles; whole-paper-method-review-open",
                   evidence_selection="individually-reviewed-complete-named-context-census", extraction_score=None)
        rendered[pid] = dict(record, primary=anchor)
    return rendered


def update_checksums(before, after):
    sums = checksums(before[SUMS])
    for name, data in after.items():
        if name.startswith(DATA + "/"):
            sums[Path(name).name] = hashlib.sha256(data).hexdigest()
    eol = "\r\n" if before[SUMS].count(b"\r\n") == before[SUMS].count(b"\n") else "\n"
    after[SUMS] = "".join(h + "  " + n + eol for n, h in sorted(sums.items())).encode()


def transition(cache):
    before = {name: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + name], cwd=ROOT)
              for name in [*META, SUMS, REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3], META[7], REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Previous catalog differs")
    source = read(ROOT / SOURCE)
    verify_roles(papers, cache, source)
    groups = []
    for tid, roles in source["roles"].items():
        tool = next(t for t in tools if t["id"] == tid)
        require(set(tool["papers"]) == roles.keys() and tool["implementation_status"] == "missing", "Tool coverage differs")
        tool.update(implementation_scope=SCOPES[tid], validation_note="Vendor runtime analysis skipped. See documented prerequisites.",
                    current_documentation="docs/" + GUIDE, source_role_qualification=SOURCE)
        rendered = review_uses(papers, ledger, tid, roles, SOURCE)
        groups.append((tool, rendered))
    summary.update(illumina_study_roles=SOURCE, reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"] - len(ledger["reviews"]))
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Updated catalog differs")
    after = {n: encode(v) for n, v in zip([*META[:3], META[7]], [papers, tools, summary, ledger])}
    notice = ("Illumina sequencing workflows in six studies",
              "250 papers · 248 validated tool families (49 native, 199 upstream) · 2,588 reviewed observations · 207 pending observations · 205 missing labels",
              "Seven reviewed uses cover NextSeq demultiplexing, yeast RNA alignment, human single-cell preprocessing and pedigree-aware germline calling.",
              "Vendor execution is skipped. BCL Convert needs an eligible run and authorized installation. DRAGEN needs a licensed platform and the study-specific module and inputs.",
              GUIDE, "illumina-study-notice", "scds-study-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, notice,
                                      guide_label="Study methods and runtime requirements"))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
