# SPDX-License-Identifier: GPL-3.0-or-later
"""Keep the dated public action list consistent with its source tables."""
import csv
import io
import sys
from contextlib import redirect_stderr, redirect_stdout
from unittest.mock import patch
import unittest
from collections import defaultdict
from pathlib import Path


if __package__:
    from . import check_pending_evidence as checks
else:
    import check_pending_evidence as checks


DOCS = Path(__file__).resolve().parents[2] / "docs" / "literature"
EDITION = DOCS / "catalog-20261226-r2"


def records(name):
    with (EDITION / name).open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


class CatalogHandoverTest(unittest.TestCase):
    def test_offline_actions_skip_exclusions_and_preserve_versions(self):
        with patch.object(checks.urllib.request, "urlopen", side_effect=AssertionError("Unexpected network")):
            rows = {row[0]: row for row in checks.pending()}
        self.assertEqual(15, len(rows))
        self.assertNotIn("review-rerio", rows)
        self.assertNotIn("cellranger", rows)
        self.assertIn("EditCo", rows["ice-analysis"][-1])
        self.assertIn("v0.3.2", rows["review-longread-umi"][-1])
        self.assertNotIn("review-medaka", rows)
        self.assertEqual(4, sum(bool(row[4]) for row in rows.values()))

    def test_medaka_attribution_still_checked_outside_pending_list(self):
        uses = list(records("tool-uses.tsv"))
        medaka, = (r for r in uses if r["tool_id"] == "review-medaka")
        self.assertEqual(("P054", ""), (medaka["paper_id"], medaka["version"]))
        medaka["version"] = "1.12.1"
        with patch.object(checks, "read_table", side_effect=lambda name:
                          uses if name == "tool-uses.tsv" else list(records(name))):
            with self.assertRaisesRegex(ValueError, "paper, tool and version"):
                checks.pending()

    def check_source_problem(self, code, message, **kwargs):
        output, errors = io.StringIO(), io.StringIO()
        with patch.object(checks.urllib.request, "urlopen", **kwargs), \
                patch.object(sys, "argv", ["check_pending_evidence.py", "--fetch"]), \
                redirect_stdout(output), redirect_stderr(errors):
            self.assertEqual(code, checks.main())
        self.assertEqual("", output.getvalue())
        self.assertIn(message, errors.getvalue())

    def test_changed_article_withholds_entire_report(self):
        self.check_source_problem(2, "FAIL2", return_value=io.BytesIO(b"<article/>"))

    def test_unavailable_article_skips_verification(self):
        self.check_source_problem(3, "SKIP3", side_effect=OSError("offline"))

    def test_search_links_and_counts(self):
        text = (DOCS / "toolbox-handover.md").read_text(encoding="utf-8")
        for name in ("README.md", "tool-uses.tsv", "implementation-status.tsv"):
            self.assertIn(f"]({EDITION.name}/{name})", text)
        uses = list(records("tool-uses.tsv"))
        pairs = {(r["paper_id"], r["tool_id"]) for r in uses}
        self.assertIn(f"{len(uses):,} uses across {len(pairs):,} paper–tool pairs", text)

    def test_pending_filter_counts(self):
        text = (DOCS / "toolbox-handover.md").read_text(encoding="utf-8")
        pending = [line for line in text.splitlines() if line.startswith("**Pending work.**")]
        self.assertEqual(len(pending), 1)
        statuses = [r["project_status"] for r in records("implementation-status.tsv")]
        for status in ("missing", "needs-project-review"):
            self.assertIn(f"`--status {status}` for {statuses.count(status)} ", pending[0])

    def test_skipped_operations_and_studies(self):
        text = (DOCS / "toolbox-handover.md").read_text(encoding="utf-8")
        self.assertIn("](rerio.md)", text)
        self.assertIn("Guppy 6.5.7 execution remains skipped", text)
        self.assertIn("](medaka.md)", text)
        self.assertIn("P054 consensus execution remains skipped", text)
        section = text.split("## Skipped analyses for 26 December 2026\n", 1)[1].split("\n## ", 1)[0]
        groups = {
            "Missing implementations": "missing",
            "Operations awaiting review": "needs-project-review",
            "Excluded by request": "excluded-by-user",
        }
        expected = {r["tool"]: r for r in records("implementation-status.tsv")
                    if r["project_status"] in groups.values()}
        studies = defaultdict(list)
        for r in records("tool-uses.tsv"):
            studies[r["tool_id"]].append(r["paper_id"])

        seen = set()
        for block in section.split("\n### ")[1:]:
            heading, table = block.split("\n", 1)
            status = groups[heading]
            entries = [line for line in table.splitlines() if line.startswith("|")][2:]
            for line in entries:
                tool, scope, action = (s.strip() for s in line.strip("|").split("|"))
                self.assertNotIn(tool, seen)
                seen.add(tool)
                record = expected[tool]
                self.assertEqual(record["project_status"], status, tool)
                papers = set(studies[record["tool_id"]])
                self.assertEqual(scope, str(len(papers)) if status == "excluded-by-user"
                                 else ", ".join(sorted(papers)), tool)
                self.assertTrue(action, tool)
        self.assertEqual(seen, set(expected))
        uses = [paper for tool in expected.values() for paper in studies[tool["tool_id"]]]
        self.assertIn(f"Skip these {len(expected)} labels", section)
        self.assertIn(f"{len(uses)} uses in {len(set(uses))} papers", section)
        open_count = sum(r["project_status"] != "excluded-by-user" for r in expected.values())
        self.assertIn(f"{open_count} open items", section)


if __name__ == "__main__":
    unittest.main()
