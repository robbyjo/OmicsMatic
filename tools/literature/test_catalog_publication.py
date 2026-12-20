#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Publication transitions with the prior edition's checked-in backlog."""
import tempfile
import unittest
from pathlib import Path

from roll_catalog import publish_sources, qualify_existing


class PublicationTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.previous = Path(temp.name) / "catalog-20261215"
        self.backlog = self.previous.parent / "public-source-backlog-20261215.tsv"
        self.header = "tool_id\timplementation_source\n"
        self.row = "flye\tsrc/main/java/org/jlinalg/cli/FlyeCli.java\n"
        self.backlog.write_text(self.header + self.row, encoding="utf8")
        self.tools = {"flye": {"source_publication": "pending publication", "public_source_url": "-"}}

    def publish(self, *keys):
        return publish_sources(self.previous, dict(previous="20261215", publish_sources=keys), self.tools)

    def qualify(self, **overrides):
        item = dict(tool_id="ccs", project_status="upstream-adapter-validated",
                    implementation_source="src/main/java/org/jlinalg/cli/PacBioCcsCli.java")
        item.update(overrides)
        qualify_existing({"qualified_tools": [item]}, self.tools)

    def test_qualify_existing(self):
        original = dict(project_status="needs-project-review", source_publication="", tool="CCS")
        self.tools["ccs"] = original
        self.qualify()
        self.assertEqual(self.tools["ccs"]["source_publication"], "published")
        self.assertEqual(self.tools["ccs"]["tool"], original["tool"])
        self.assertEqual(original["project_status"], "needs-project-review")
        with self.assertRaises(ValueError):
            self.qualify()

    def test_bad_qualification(self):
        with self.assertRaises(ValueError):
            self.qualify()
        self.tools["ccs"] = dict(project_status="missing", source_publication="")
        with self.assertRaises(ValueError):
            self.qualify(implementation_source="src/main/java/../B.java")
        with self.assertRaises(ValueError):
            self.qualify(project_status="general-runtime")

    def test_carry_and_close(self):
        self.assertEqual(self.publish()[1][0]["tool_id"], "flye")
        self.assertEqual(self.publish("flye")[1], [])
        self.assertTrue(self.tools["flye"]["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/FlyeCli.java"))
        self.assertEqual(self.tools["flye"]["source_publication"], "published")
        self.assertEqual(self.backlog.read_text(encoding="utf8"), self.header + self.row)
        self.backlog.write_text(self.header, encoding="utf8")
        self.assertEqual(self.publish(), (["tool_id", "implementation_source"], []))

    def test_absent_publication(self):
        with self.assertRaises(ValueError):
            self.publish("other")

    def test_duplicate_publication(self):
        with self.assertRaises(ValueError):
            self.publish("flye", "flye")

    def test_incomplete_backlog(self):
        self.backlog.write_text(self.header, encoding="utf8")
        with self.assertRaises(ValueError):
            self.publish()

    def test_invalid_path(self):
        self.backlog.write_text(self.header + self.row.replace("org/", "../"), encoding="utf8")
        with self.assertRaises(ValueError):
            self.publish("flye")


if __name__ == "__main__":
    unittest.main()
