#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Publication transitions with the prior edition's checked-in backlog."""
import csv
import io
import json
import runpy
import tempfile
import unittest
from pathlib import Path

from roll_catalog import ROOT, additional_uses, build, digest, publish_sources, qualify_existing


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

    def test_study_workflow_requires_explicit_scope(self):
        self.tools["ccs"] = dict(project_status="study-specific-workflow", source_publication="")
        for invalid in (None, "", "  "):
            with self.assertRaises(ValueError):
                self.qualify(scope=invalid)
        self.qualify(scope="Only the named, independently tested table operation.")
        self.assertEqual(self.tools["ccs"]["source_publication"], "published")
        with self.assertRaises(ValueError):
            self.qualify(scope="Already qualified")

    def test_external_annotations_stay_separate(self):
        self.tools["ccs"] = dict(project_status="external-annotation", source_publication="")
        with self.assertRaises(ValueError):
            self.qualify(scope="Data resource")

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


class AdditionalUsesTest(unittest.TestCase):
    def setUp(self):
        self.papers = {"P247": {"pmcid": "PMC12597825"}}
        self.tools = {"bcftools": {"tool": "BCFtools"}}
        self.base = "https://pmc-oa-opendata.s3.amazonaws.com/PMC12597825.1/"
        self.item = dict(paper_id="P247", tool_id="bcftools", version="", use="Test operation.",
                         evidence_kind="supplementary methods", evidence_section="Methods",
                         source_url=self.base + "41588_2025_2362_MOESM1_ESM.pdf#page=6",
                         source_file="P247-1.pdf", source_sha256=digest(b"fixture"))

    def rows(self, *items, prior=(), sources=None):
        return additional_uses(dict(additional_uses=list(items)), self.papers, self.tools, prior, sources)

    def test_optional_and_shared_sources(self):
        self.assertEqual(additional_uses({}, self.papers, self.tools, []), [])
        other = dict(self.item, use="Another operation.", version="1.21",
                     source_url=self.item["source_url"].replace("page=6", "page=2"))
        xml = dict(self.item, use="XML operation.", source_url=self.base + "PMC12597825.1.xml",
                   source_file="P247.xml")
        readme = dict(self.item, use="Repository operation.", source_file="P247-README.md",
                      source_url="https://raw.githubusercontent.com/org/repo/" + "a"*40 + "/README.md")
        rows = self.rows(self.item, other, xml, readme)
        self.assertEqual([row["version"] for row in rows], ["", "1.21", "", ""])
        self.assertEqual([row["source_url"] for row in rows],
                         [item["source_url"] for item in (self.item, other, xml, readme)])
        self.assertEqual(rows[0]["tool"], "BCFtools")
        self.assertNotIn("source_file", rows[0])
        with self.assertRaises(ValueError):
            self.rows(dict(readme, source_url=readme["source_url"].replace("a"*40, "main")))

    def test_reject_unlinked_and_malformed(self):
        for data in (None, {}, [1], [{}], [dict(self.item, report={})]):
            with self.subTest(data=data), self.assertRaises(ValueError):
                additional_uses(dict(additional_uses=data), self.papers, self.tools, [])
        url = self.item["source_url"]
        for fields in (dict(paper_id="P017"), dict(paper_id="R047"), dict(tool_id="unknown"),
                       dict(use=""), dict(version=None), dict(evidence_kind=" "), dict(evidence_section="x\ny"),
                       dict(source_sha256="a"*63), dict(source_sha256="z"*64), dict(source_file="../P247-1.pdf"),
                       dict(source_file="P248-1.pdf"), dict(source_file="P247.xml"),
                       dict(source_url=url.replace("https:", "http:")), dict(source_url=url.replace("page=6", "page=0")),
                       dict(source_url=url + "#page=2"), dict(source_url=url.replace("PMC12597825", "PMC12443626"))):
            with self.subTest(fields=fields), self.assertRaises(ValueError):
                self.rows(dict(self.item, **fields))

    def test_duplicate_use_or_conflicting_file(self):
        prior = self.rows(self.item)
        with self.assertRaises(ValueError):
            self.rows(dict(self.item, use="TEST   operation.", version="1.21"), prior=prior)
        for other in (self.item, dict(self.item, use="Another.", source_sha256=digest(b"changed")),
                      dict(self.item, use="Another.", source_file="P247-2.pdf"),
                      dict(self.item, use="Another.", source_url=self.base + "other.pdf")):
            with self.subTest(other=other), self.assertRaises(ValueError):
                self.rows(self.item, other)

    def test_missing_or_stale_bytes(self):
        with tempfile.TemporaryDirectory() as folder:
            directory = Path(folder)
            path = directory / self.item["source_file"]
            with self.assertRaises(ValueError):
                self.rows(self.item, sources=directory)
            path.write_bytes(b"fixture")
            self.assertEqual(self.rows(self.item, sources=directory), self.rows(self.item))
            path.write_bytes(b"changed")
            with self.assertRaises(ValueError):
                self.rows(self.item, sources=directory)

    def test_appended_after_new_study_without_rewriting_citations(self):
        manifest = json.loads((ROOT / "catalog-20261220/review.json").read_bytes())
        previous = ROOT / ("catalog-" + manifest["previous"])
        original = build(previous, dict(manifest, additional_uses=[]))
        extended = build(previous, dict(manifest, additional_uses=[self.item]))
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual(original[name], extended[name])
        self.assertTrue(extended["tool-uses.tsv"].startswith(original["tool-uses.tsv"]))
        self.assertTrue(original["tool-uses.tsv"].splitlines()[-1].startswith(b"R047\t"))
        self.assertEqual(extended["tool-uses.tsv"].splitlines()[-1].split(b"\t")[:4],
                         [b"P247", b"bcftools", b"BCFtools", b""])

        def counts(tables):
            rows = csv.DictReader(io.StringIO(tables["implementation-status.tsv"].decode()), delimiter="\t")
            row = next(r for r in rows if r["tool_id"] == "bcftools")
            return int(row["papers"]), int(row["observations"])

        papers, uses = counts(original)
        self.assertEqual(counts(extended), (papers, uses + 1))

    def test_verifier_preserves_order_and_citation_links_after_retirement(self):
        check = runpy.run_path(str(ROOT / "omics-catalog/verify.py"))["check_retained"]
        first = dict(paper_id="P247", tool_id="bcftools", use_summary="Earlier use.", observation_row="2",
                     project_status="missing", source_publication="", supplementary_url="")
        second = dict(first, observation_row="3", use_summary="Later use.", supplementary_url=self.item["source_url"])
        previous = [dict(paper_id="P017"), first, second]
        one = dict(first, observation_row="1", project_status="native-subset-validated", source_publication="published")
        two = dict(second, observation_row="2")
        self.assertEqual(check(previous, [one, two, dict(paper_id="R047")], {"P247"}), [first, second])
        for rows in ([one], [two, one], [one, second], [one, dict(two, use_summary="Replaced.")],
                     [dict(one, supplementary_url=second["supplementary_url"]), dict(two, supplementary_url="")]):
            with self.subTest(rows=rows), self.assertRaises(AssertionError):
                check(previous, rows, {"P247"})

    def test_verifier_rejects_extra_changed_or_cited_tail(self):
        check = runpy.run_path(str(ROOT / "omics-catalog/verify.py"))["check_appended"]
        review = dict(added=[dict(observations=[])], additional_uses=[self.item])
        retained = [dict(paper_id="P247", tool_id="bcftools", use_summary="Previously reviewed.")]
        row = dict(self.rows(self.item)[0], version_evidence="no-supplement", supplementary_url="",
                   supplementary_version="", supplementary_type="")
        self.assertEqual(check([row], review, retained, self.tools), 1)
        for rows in ([], [row, row], [dict(row, version="1.21")], [dict(row, source_url=self.base)],
                     [dict(row, supplementary_url=self.item["source_url"])]):
            with self.subTest(rows=rows), self.assertRaises(AssertionError):
                check(rows, review, retained, self.tools)


if __name__ == "__main__":
    unittest.main()
