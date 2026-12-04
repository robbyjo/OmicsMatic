"""Publish the two inferCNV uses after auditing all 250 primary texts."""
import argparse
import json
from pathlib import Path
import re
import subprocess

import gsva_study_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, REGISTRY = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.REGISTRY
BASE = "7fc2ac808b13754d21030a7b4d942da96501a20f"
SOURCE = "docs/literature/infercnv/SOURCE-ROLES.json"


def totals():
    return dict(previous.totals(), reviewed_uses=2720, pending_uses=103)


def transition(cache):
    before = {p: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + p], cwd=ROOT)
              for p in [*META, SUMS, REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger = [json.loads(before[p]) for p in keys]
    registry = json.loads(before[REGISTRY])
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Previous inventory changed")
    tool = next(t for t in tools if t["id"] == "infercnv")
    definition = next(t for t in registry if t["id"] == "infercnv")
    census = read(ROOT / SOURCE)
    verify_roles(papers, cache, census, {"infercnv": re.compile(definition["pattern"], re.I)})
    roles = census["roles"]["infercnv"]
    require(set(roles) == set(tool["papers"]) == {"P039", "P225"}, "Paper membership differs")
    reviewed = review_uses(papers, ledger, "infercnv", roles, SOURCE)
    tool.update(source_role_qualification=SOURCE, source_roles_reviewed=len(roles))
    summary.update(reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"] - len(ledger["reviews"]))
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Review arithmetic differs")
    notice = ("How two human studies used inferCNV",
              "250 papers · 269 validated tool families (55 native, 214 upstream) · 2,720 reviewed observations · 103 pending observations · 193 missing labels",
              "The melanoma study profiled two RNA assays separately. The cortical study reported six-state dosage calls and a separate continuous expression heatmap.",
              "Explicitly select the reference cells and HMM settings. The cortical study does not report the contingency counts needed to repeat its reported test.",
              "infercnv-studies.md", "infercnv-roles-notice", "gsva-study-notice")
    after = {p: encode(v) for p, v in zip(keys, (papers, tools, summary, ledger))}
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, reviewed)], None, notice,
                                      guide_label="Study inputs, versions and reported endpoints"))
    update_checksums(before, after)
    return before, after


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", required=True, type=Path)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    before, after = transition(args.xml_cache)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(json.dumps(totals(), indent=2))
