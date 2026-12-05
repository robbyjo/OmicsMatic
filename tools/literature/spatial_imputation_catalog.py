"""Rebuild the two spatial atlas reviews and the two additional imputation tool records."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET

import clpp_fastgwa_catalog as previous
from catalog_count_invariants import validate
from catalog_fixed_cohort import verify_fixed_cohort
from illumina_study_catalog import paragraphs, review_uses, update_checksums
from majiq_catalog import encode
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS = previous.ROOT, previous.META, previous.DATA, previous.SUMS
BASE = "2449197d00e9bf6339969d02daf773994c7145a5"
REGISTRY = "docs/literature/spatial-imputation/REGISTRY.json"
SOURCE = "docs/literature/spatial-imputation/SOURCE-ROLES.json"
GUIDE = "spatial-imputation-studies.md"
NEW = {
    "tissue-sc": ("TISSUE", r"(?-i:\b(?:TISSUE|tissue-sc)\b)", "Uncertainty-aware spatial expression imputation and differential testing"),
    "spage": ("SpaGE", r"\bSpaGE\b", "Spatial gene-expression imputation from a reference expression matrix"),
}
ROLES = {
    ("tangram", "P009"): ("Impute unmeasured expression in mouse brain MERFISH cells",
        "TISSUE ran Tangram and SpaGE as separate expression predictors with single-cell RNA references. For differential genes the authors required P < 0.05 and the same effect direction with both imputations.",
        "Exact gene-level replay requires the reference data, cells, gene folds and TISSUE uncertainty estimates.", "1.0.3", 106),
    ("tangram", "P094"): ("Project reference cell types onto human fetal face Visium spots",
        "Three author notebooks map marker-selected single-cell reference clusters to Visium spots for 500 epochs and project the cleaned cell-type labels. The reference came from the same sample when available.",
        "Use the section-specific reference and spots for this run. The Stereo-seq cell annotations in this study came from CellTypist.", None, 30),
    ("tissue-sc", "P009"): ("Quantify uncertainty and test genes and gene signatures after spatial imputation",
        "TISSUE wrapped SpaGE and Tangram, used 10-fold cross-validation and four gene groups, and used 100 multiple imputations for tests. Targeted signature comparisons report the SpaGE-based P values.",
        "Preserve both imputation branches for the differential-gene filter and the study's difference between measured and imputed expression.", "0.0.2", 106),
    ("spage", "P009"): ("Impute expression for external clock transfer and for uncertainty-aware analysis",
        "SpaGE supplied missing clock genes using the training expression reference and 15 principal vectors. Negative predictions were clipped for that clock-transfer step. SpaGE also served as a separate predictor alongside Tangram in TISSUE.",
        "The authors date their SpaGE source access to September 1, 2022. The external-clock and TISSUE analyses have different reference and preprocessing choices.", None, 106),
}


def totals():
    old = previous.totals()
    return dict(old, observations=old["observations"] + 2, reviewed_uses=old["reviewed_uses"] + 4,
                pending_uses=old["pending_uses"] - 2, missing_labels=old["missing_labels"] + 2,
                provider_definitions=old["provider_definitions"] + 2, named_labels=old["named_labels"] + 2)


def census(papers, cache, patterns):
    verify_fixed_cohort(ROOT, ROOT / DATA, papers)
    found = {tid: {} for tid in patterns}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Frozen article differs: " + paper["pmcid"])
        rows = list(paragraphs(ET.fromstring(raw)))
        for tid, pattern in patterns.items():
            anchors = []
            for row in rows:
                match = pattern.search(row["match_text"])
                if match:
                    anchors.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                        paragraph_sha256=hashlib.sha256(row["text"].encode()).hexdigest(), matched_text=match[0]))
            if not anchors:
                continue
            key = (tid, paper["paper_id"])
            require(key in ROLES, "Additional source passage requires review: " + str(key))
            role, summary, scope, version, primary = ROLES[key]
            require(any(a["paragraph_index"] == primary for a in anchors), "Missing primary passage")
            found[tid][paper["paper_id"]] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                        named_paragraphs=anchors, primary_paragraph_index=primary, role=role, use_summary=summary,
                        scope=scope, version_reported=version, review_disposition="direct")
    require({(tid, pid) for tid, records in found.items() for pid in records} == set(ROLES), "Use census changed")
    return dict(checked_papers=len(papers), roles=found)


def transition(cache):
    before = {n: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + n], cwd=ROOT)
              for n in [*META, SUMS, previous.REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*keys, previous.REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Preceding catalog differs")
    selected = {"tangram": next(t for t in tools if t["id"] == "tangram")}
    tangram_pattern = r"(?-i:\b(?:Tangram|tangram-sc)\b)"
    selected["tangram"]["pattern"] = tangram_pattern
    next(t for t in registry if t["id"] == "tangram")["pattern"] = tangram_pattern
    for tid, (name, pattern, role) in NEW.items():
        require(all(t["id"] != tid for t in registry + tools), "Tool already registered: " + tid)
        note = "Spatial imputation workflow awaits qualification on the original software and study inputs."
        definition = dict(id=tid, name=name, pattern=pattern, role=role, current_coverage="missing",
                          existing_source=None, coverage_note=note)
        registry.append(definition)
        tool = dict(definition, papers=["P009"], paper_count=1, implementation_status="missing",
                    implementation_source=None, implementation_scope=note, validation_note=note)
        tools.append(tool)
        selected[tid] = tool
    source = census(papers, cache, {tid: re.compile(t["pattern"], re.I) for tid, t in selected.items()})
    groups = []
    for tid, tool in selected.items():
        records = source["roles"][tid]
        require(set(records) == set(tool["papers"]), "Recorded paper membership differs")
        if tid in NEW:
            paper = next(p for p in papers if p["paper_id"] == "P009")
            record = records["P009"]
            anchor = next(a for a in record["named_paragraphs"] if a["paragraph_index"] == record["primary_paragraph_index"])
            paper["tools"].append(dict(tool_id=tid, tool=tool["name"], usage_context="analysis-method-description",
                 evidence_paragraph_sha256=anchor["paragraph_sha256"], evidence_source_kind="primary-jats",
                 evidence_locator=paper["fulltext_url"] + " (section: " + anchor["section"] + ")"))
        groups.append((tool, review_uses(papers, ledger, tid, records, SOURCE)))
        if tid in NEW:
            use = next(u for u in paper["tools"] if u["tool_id"] == tid)
            review = next(r for r in ledger["reviews"] if r["tool_id"] == tid and r["pmcid"] == paper["pmcid"])
            review.update(evidence_source_kind="primary-jats", evidence_locator=use["evidence_locator"],
                          usage_context=use["usage_context"])
        tool.update(source_roles_reviewed=len(records), source_role_qualification=SOURCE)
    expected = totals()
    summary.update(current_effective_registry=REGISTRY, distinct_named_tools=len(tools),
                   implementation_status_counts=dict(Counter(t["implementation_status"] for t in tools)),
                   paper_tool_observations=sum(len(p["tools"]) for p in papers),
                   reviewed_tool_uses=len(ledger["reviews"]), pending_tool_use_reviews=expected["pending_uses"],
                   spatial_imputation_role_qualification=SOURCE)
    require(validate(papers, tools, summary, ledger, registry) == expected, "New spatial review totals differ")
    after = {n: encode(v) for n, v in zip([*keys, REGISTRY, SOURCE], [papers, tools, summary, ledger, registry, source])}
    notice = ("Spatial expression imputation and cell-type mapping",
              f"{expected['papers']} papers · {expected['named_labels']} named labels · {expected['scoped_families']} validated families "
              f"({expected['native']} native, {expected['upstream']} upstream) · {expected['observations']:,} paper–tool observations · "
              f"{expected['reviewed_uses']:,} reviewed · {expected['pending_uses']} pending · {expected['missing_labels']} missing labels",
              "Tangram had two distinct roles. The mouse ageing study also used TISSUE and SpaGE.",
              "For expression imputation, recover the two predictors and TISSUE testing settings. For the facial atlas, recover each section's reference and cluster mapping.",
              GUIDE, "spatial-imputation-notice", "clpp-fastgwa-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, notice, guide_label="Study methods and input requirements"))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    if args.apply:
        (ROOT / SOURCE).parent.mkdir(exist_ok=True, parents=True)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
