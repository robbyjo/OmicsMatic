"""Publish five Cytoscape uses after auditing all 250 primary texts."""
import argparse
import json
from pathlib import Path
import re
import subprocess

import infercnv_companions_catalog as previous
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, REGISTRY = previous.ROOT, previous.META, previous.DATA, previous.SUMS, previous.REGISTRY
BASE = "464ea53840bc7037645a048abacba90642398e34"
SOURCE = "docs/literature/cytoscape/SOURCE-ROLES.json"


def totals():
    return dict(previous.totals(), reviewed_uses=2731, pending_uses=98)


def transition(cache):
    before = {p: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + p], cwd=ROOT)
              for p in [*META, SUMS, REGISTRY]}
    keys = [*META[:3], META[7]]
    papers, tools, summary, ledger = [json.loads(before[p]) for p in keys]
    registry = json.loads(before[REGISTRY])
    require(validate(papers, tools, summary, ledger, registry) == previous.totals(), "Previous inventory changed")
    tool = next(t for t in tools if t["id"] == "cytoscape")
    definition = next(t for t in registry if t["id"] == "cytoscape")
    census = read(ROOT / SOURCE)
    verify_roles(papers, cache, census, {"cytoscape": re.compile(definition["pattern"], re.I)})
    roles = census["roles"]["cytoscape"]
    require(set(roles) == set(tool["papers"]) == {"P032", "P038", "P046", "P098", "P155"}, "Paper membership differs")
    reviewed = review_uses(papers, ledger, "cytoscape", roles, SOURCE)
    tool.update(source_role_qualification=SOURCE, source_roles_reviewed=len(roles))
    summary.update(reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"] - len(ledger["reviews"]))
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Review arithmetic differs")
    notice = ("Cytoscape network methods in five human studies",
              "250 papers · 269 validated tool families (55 native, 214 upstream) · 2,731 reviewed observations · 98 pending observations · 197 missing labels",
              "The studies imported pathway, protein-similarity, transcription-factor and enrichment graphs. One used the STRING app, and another shared three interactive desktop sessions.",
              "Select the network input and version documented for each study. Use the original STRING app or session when the reported display depends on those features.",
              "cytoscape-studies.md", "cytoscape-roles-notice", "infercnv-companions-notice")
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
