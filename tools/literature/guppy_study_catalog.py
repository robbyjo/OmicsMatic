"""Replay the five Guppy paper reviews and the independently validated downstream quality filter."""
import argparse
import json
import re
import subprocess
from pathlib import Path

import cause_study_catalog as prior
from catalog_count_invariants import validate
from illumina_study_catalog import review_uses, update_checksums, verify_roles
from majiq_catalog import encode, read
from paper_role_publication import publish_review_views, require, update_outputs

ROOT, META, DATA, SUMS, REGISTRY = prior.ROOT, prior.META, prior.DATA, prior.SUMS, prior.REGISTRY
BASE = "27e3453d7e4a9017392a42eb8ff2e2d6ff58fcda"
DIR = "docs/literature/guppy-studies/"
SOURCE = DIR + "SOURCE-ROLES.json"
QUAL = DIR + "QUALIFICATION.json"
GUIDE = "nanopore-qscore.md"
SCOPE = "Java selects reads by Guppy-reported Q scores from basecalled summaries and FASTQs. Guppy signal-to-sequence basecalling remains pending."
ACTION = "Use ge for inclusive and gt for strict thresholds. Supply existing basecalled files. Guppy execution is skipped pending a properly authorized installation, inputs and matching models."


def totals():
    return dict(prior.totals(), reviewed_uses=2595, pending_uses=200)


def transition(cache):
    before = {name: subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + name], cwd=ROOT)
              for name in [*META, SUMS, REGISTRY]}
    papers, tools, summary, ledger, registry = [json.loads(before[name]) for name in [*META[:3], META[7], REGISTRY]]
    require(validate(papers, tools, summary, ledger, registry) == prior.totals(), "Previous catalog differs")
    source = read(ROOT / SOURCE)
    verify_roles(papers, cache, source, patterns={"guppy": re.compile(r"\bGuppy\b", re.I)})
    q = read(ROOT / QUAL)
    for label, count, operator in (("DNA", 9065, "ge"), ("RNA", 8222, "gt")):
        c = q["comparisons"][label]
        require(c["all_original_rows_and_flags_matched"] and c["summary_reads"] == "10000"
                and c["selected_reads"] == str(count) and c["rule"] == operator, "Missing released read comparisons")
    require(q["caller_executed"] is False and q["fastq"]["inclusive_exact_fastq"] and q["fastq"]["strict_empty"]
            and q["fastq"]["incomplete_join_exit"] == 2, "Missing FASTQ or error control")
    roles = source["roles"]["guppy"]
    tool = next(t for t in tools if t["id"] == "guppy")
    require(set(tool["papers"]) == roles.keys() and tool["implementation_status"] == "missing", "Prior Guppy coverage differs")
    rendered = review_uses(papers, ledger, "guppy", roles, SOURCE)
    tool.update(implementation_scope=SCOPE, source_role_qualification=SOURCE, current_documentation="docs/" + GUIDE,
                native_helper_source="src/main/java/org/jlinalg/cli/NanoporeQscoreCli.java", source_roles_reviewed=len(roles),
                validation_note="The native filter matched vendor pass/fail decisions on two public runs and retained the original FASTQ at an exact cutoff. Basecalling is skipped.",
                downstream_quality_filter_qualification=QUAL)
    summary.update(guppy_study_roles=SOURCE, reviewed_tool_uses=len(ledger["reviews"]),
                   pending_tool_use_reviews=summary["paper_tool_observations"]-len(ledger["reviews"]))
    require(validate(papers, tools, summary, ledger, registry) == totals(), "Updated catalog differs")
    after = {n: encode(v) for n, v in zip([*META[:3], META[7]], [papers, tools, summary, ledger])}
    notice = ("Guppy basecalling in five studies and native read-quality selection",
              "250 papers · 249 validated tool families (49 native, 200 upstream) · 2,595 reviewed observations · 200 pending observations · 204 missing labels",
              SCOPE, ACTION, GUIDE, "guppy-study-notice", "cause-study-notice")
    after.update(publish_review_views(before, META, papers, tools, summary, [(tool, rendered)], None, notice))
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
