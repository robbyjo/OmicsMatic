# SPDX-License-Identifier: GPL-3.0-or-later
"""Keep the dated public action list consistent with its source tables."""
import csv
import unittest
from collections import defaultdict
from pathlib import Path


DOCS = Path(__file__).resolve().parents[2] / "docs" / "literature"
EDITION = DOCS / "catalog-20261225-r12"


def records(name):
    with (EDITION / name).open(encoding="utf-8-sig", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


class CatalogHandoverTest(unittest.TestCase):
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
        section = text.split("## Skipped analyses for 25 December 2026\n", 1)[1].split("\n## ", 1)[0]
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
