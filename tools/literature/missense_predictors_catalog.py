"""Replay the full-text review of SIFT and PolyPhen annotations in human genetics papers."""
import argparse
import json
from pathlib import Path
import re
import subprocess

import predictdb_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs


ROOT, META, DATA, SUMS, REGISTRY = (
    previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.REGISTRY
)
BASE = "59ea7aafa89a8b5eedd0fcd52c42e3d97c21f635"
SOURCE = "docs/literature/missense-predictors/SOURCE-ROLES.json"
GUIDE = "missense-predictors.md"
COMMON = {"P041", "P074", "P127", "P152", "P154", "P197", "P204", "P222"}
PENDING = {"sift": COMMON | {"P196"}, "polyphen": COMMON}
ALREADY_REVIEWED = {"sift": {"P192"}, "polyphen": set()}
ADDITIONS = {"P172", "P180"}


def totals():
    return dict(previous.totals(), observations=2816, reviewed_uses=2651, pending_uses=165)


def update_tool(papers, tool, ledger, records):
    tid = tool["id"]
    direct = {pid: row for pid, row in records.items() if row["review_disposition"] == "direct"}
    require(set(records) - set(direct) == {"P091"} and records["P091"]["review_disposition"] == "embedded",
            f"{tid}: expected only the REVEL component mention outside the catalog")
    require(set(direct) == PENDING[tid] | ALREADY_REVIEWED[tid] | ADDITIONS,
            f"{tid}: direct study uses differ")
    previously_cataloged = PENDING[tid] | ALREADY_REVIEWED[tid]
    require(set(tool["papers"]) == previously_cataloged and tool["paper_count"] == len(previously_cataloged)
            and tool["implementation_status"] == "existing-lookup", f"{tid}: unexpected prior inventory")
    old_by_pmcid = {r["pmcid"]: r for r in ledger["reviews"] if r["tool_id"] == tid}
    old_rendered = {}
    for paper in papers:
        pid = paper["paper_id"]
        uses = [row for row in paper["tools"] if row["tool_id"] == tid]
        require(len(uses) == int(pid in previously_cataloged), f"{pid} {tid}: unexpected prior paper observation")
        require((paper["pmcid"] in old_by_pmcid) == (pid in ALREADY_REVIEWED[tid]),
                f"{pid} {tid}: unexpected prior review")
        if pid not in direct:
            continue
        record = direct[pid]
        primary = [a for a in record["named_paragraphs"] if a["paragraph_index"] == record["primary_paragraph_index"]]
        require(len(primary) == 1, f"{pid} {tid}: ambiguous primary anchor")
        anchor = primary[0]
        if uses:
            require(uses[0]["evidence_paragraph_sha256"] == anchor["paragraph_sha256"],
                    f"{pid} {tid}: reviewed evidence differs from previous primary anchor")
        if pid in ADDITIONS:
            require(anchor["section"].startswith("Results"), f"{pid} {tid}: missing Results evidence")
            paper["tools"].append(dict(tool_id=tid, tool=tool["name"], usage_context="reported-annotation",
                                       evidence_paragraph_sha256=anchor["paragraph_sha256"],
                                       evidence_locator=f'{paper["fulltext_url"]} (section: {anchor["section"]})'))
        elif pid in ALREADY_REVIEWED[tid]:
            use = uses[0]
            prior = old_by_pmcid[paper["pmcid"]]
            require(use["evidence_paragraph_sha256"] == prior["evidence_paragraph_sha256"]
                    and use["use_summary"] == prior["use_summary"], f"{pid} {tid}: prior review differs")
            old_rendered[pid] = dict(record, primary=anchor, use_summary=use["use_summary"])
        else:
            require(uses[0]["review_status"].startswith("source-evidence-extracted"),
                    f"{pid} {tid}: pending source status changed")

    new_reviews = {pid: row for pid, row in direct.items() if pid not in ALREADY_REVIEWED[tid]}
    prior_count = len(ledger["reviews"])
    rendered = review_uses(papers, ledger, tid, new_reviews, SOURCE)
    # The generic review helper labels every evidence anchor "study methods". These
    # sources also contain explicit predictor outputs in Results and figure text.
    new_uses = [use for paper in papers if paper["paper_id"] in new_reviews
                for use in paper["tools"] if use["tool_id"] == tid]
    for row in [*new_uses, *ledger["reviews"][prior_count:]]:
        row["source_role_qualification"] = dict(record=SOURCE, attribution=row["evidence_section"])
    rendered.update(old_rendered)
    require(set(rendered) == set(direct), f"{tid}: implementation-plan coverage omits a direct use")
    tool.update(papers=sorted(direct), paper_count=len(direct), source_roles_reviewed=len(direct),
                source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE)
    return tool, rendered


def transition(cache):
    paths = [*META, SUMS, REGISTRY]
    before = {n: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + n], cwd=ROOT)
              for n in paths}
    papers, tools, summary, ledger, registry = [json.loads(before[n]) for n in [*META[:3], META[7], REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Prior catalog differs")
    source = read(ROOT / SOURCE)
    patterns = {row["id"]: re.compile(row["pattern"], re.I) for row in registry if row["id"] in PENDING}
    verify_roles(papers, cache, source, patterns=patterns)
    require(patterns.keys() == PENDING.keys(), "Missing predictor definition")
    groups = []
    for tid in PENDING:
        tool = next(t for t in tools if t["id"] == tid)
        groups.append(update_tool(papers, tool, ledger, source["roles"][tid]))
    original_reviews = json.loads(before[META[7]])["reviews"]
    require(ledger["reviews"][:len(original_reviews)] == original_reviews, "Previously reviewed records changed")
    summary.update(missense_predictor_study_roles=SOURCE, paper_tool_observations=sum(len(p["tools"]) for p in papers),
                   reviewed_tool_uses=len(ledger["reviews"]))
    summary["pending_tool_use_reviews"] = summary["paper_tool_observations"] - summary["reviewed_tool_uses"]
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Catalog accounting differs")
    after = {n: encode(v) for n, v in zip([*META[:3], META[7]], [papers, tools, summary, ledger])}
    notice = ("SIFT and PolyPhen missense annotations in 12 human studies",
              "250 papers · 265 validated tool families (53 native, 212 upstream) · 2,651 reviewed observations · 165 pending observations · 196 missing labels",
              "The 12 SIFT and ten PolyPhen uses include VEP lookups, transcript-specific predictions and paper-specific damaging-variant filters.",
              "Preserve transcript, model and confidence information. Use each paper’s own rules to interpret the annotation. Standalone predictor execution remains unverified.",
              GUIDE, "missense-predictors-notice", "predictdb-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, groups, None, notice,
                                      guide_label="Study annotations and interpretation"))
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
