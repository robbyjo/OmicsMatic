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

    def test_workflows_adapters_and_lookups_require_explicit_scope(self):
        for prior in ("study-specific-workflow", "existing-adapter", "existing-lookup", "existing-export"):
            with self.subTest(prior=prior):
                self.tools["ccs"] = dict(project_status=prior, source_publication="")
                for invalid in (None, "", "  "):
                    with self.assertRaisesRegex(ValueError, "explicit operation scope"):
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


class SummaryCorrectionTest(unittest.TestCase):
    def test_p234_corrects_only_the_reviewed_observation(self):
        from roll_catalog import apply_summary_correction, read
        check = runpy.run_path(str(ROOT / "omics-catalog/verify.py"))["check_retained"]
        review = json.loads((ROOT / "catalog-20261220/review.json").read_bytes())
        correction = review["summary_correction"]
        roles = json.loads((ROOT / "coloc-abf-handover/source-roles.json").read_bytes())["roles"]
        article, = [r for r in roles if r["paper_id"] == "P234"]
        self.assertEqual(correction["source_xml_sha256"], article["source_xml_sha256"])
        self.assertEqual(correction["anchors"], article["anchors"])
        previous = ROOT / "catalog-20261215"
        papers = {r["paper_id"]: r for r in read(previous / "papers.tsv") if r["paper_id"] != "P017"}
        prior = [r for r in read(previous / "tool-uses.tsv") if r["paper_id"] in papers]
        i = correction["observation_row"] - 1
        current = prior.copy()
        apply_summary_correction(review, papers, current)
        self.assertEqual([i], [j for j, (a, b) in enumerate(zip(prior, current)) if a != b])
        self.assertIn("Compared protein,", prior[i]["use_summary"])
        self.assertIn("principal-component QTL", current[i]["use_summary"])
        self.assertEqual(current[i], read(ROOT / "catalog-20261220/tool-uses.tsv")[i])
        annotated = [dict(r, observation_row=str(j), project_status="", source_publication="")
                     for j, r in enumerate(current, 1)]
        check(prior, annotated, papers, correction=correction)
        for delta in (dict(source_url="https://example.org/"), dict(use_summary="Other"), dict(anchors=[])):
            bad = dict(correction, **delta)
            with self.assertRaises(ValueError):
                apply_summary_correction(dict(review, summary_correction=bad), papers, prior.copy())
            with self.assertRaises(AssertionError):
                check(prior, annotated, papers, correction=bad)
        tampered = prior.copy()
        tampered[i] = dict(prior[i], use_summary="Changed original")
        with self.assertRaises(ValueError):
            apply_summary_correction(review, papers, tampered)
        with self.assertRaises(AssertionError):
            check(tampered, annotated, papers, correction=correction)
        annotated[i]["version"] = "5.9"
        with self.assertRaises(AssertionError):
            check(prior, annotated, papers, correction=correction)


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


class ReleaseReviewTest(unittest.TestCase):
    def setUp(self):
        self.obs = dict(paper_id="P014", tool_id="maxquant", tool="MaxQuant", version="",
                        use_summary="A study search.", evidence_kind="article", evidence_section="MS",
                        source_url="https://pmc.ncbi.nlm.nih.gov/articles/PMC123/")
        self.article = b"<article><p>MaxQuant<xref ref-type='bibr'>12</xref> (v.2.5.1.0)</p></article>"
        self.entry = dict(observation_row="1", paper_id="P014", tool_id="maxquant",
                          original_use_sha256=digest("\t".join(self.obs.values()).encode()),
                          release="2.5.1.0", scope="", source_kind="article",
                          source_url="https://pmc-oa-opendata.s3.amazonaws.com/PMC123.1/PMC123.1.xml",
                          source_file="PMC123.xml", sha256=digest(self.article), location="1",
                          anchor="MaxQuant (v.2.5.1.0")

    def amend(self, *entries, directory=None, existing=False, observation=None):
        from roll_catalog import apply_release_review
        uses = [observation or self.obs.copy()]
        citations = [dict(observation_row="1")] if existing else []
        apply_release_review(entries, {"P014": dict(pmcid="PMC123")}, uses, citations, directory)
        return uses[0]["version"], citations

    def test_checks_raw_article_and_bibliography_marker(self):
        with tempfile.TemporaryDirectory() as d:
            folder = Path(d)
            xml = folder / "PMC123.xml"
            xml.write_bytes(self.article)
            self.assertEqual(self.amend(self.entry, directory=folder), ("2.5.1.0", []))
            for delta in [dict(location="2"), dict(anchor="Other (v.2.5.1.0"), dict(sha256="0" * 64)]:
                with self.assertRaises(ValueError):
                    self.amend(dict(self.entry, **delta), directory=folder)
            xml.write_bytes(self.article + b"\n")
            with self.assertRaises(ValueError):
                self.amend(self.entry, directory=folder)

    def test_release_cannot_move_to_other_paper_tool_or_row(self):
        for delta in (dict(observation_row="0"), dict(observation_row="2"), dict(tool_id="andromeda"),
                      dict(paper_id="P144"), dict(original_use_sha256="f" * 64), dict(source_kind="unknown"),
                      dict(source_file="../PMC123.xml"), dict(release="2.5.2.0"),
                      dict(source_url=self.entry["source_url"].replace("123", "456"))):
            with self.subTest(delta=delta), self.assertRaises(ValueError):
                self.amend(dict(self.entry, **delta))
        with self.assertRaises(ValueError):
            self.amend(self.entry, observation=dict(self.obs, use_summary="A different analysis."))

    def test_release_cannot_overwrite_evidence(self):
        with self.assertRaises(ValueError):
            self.amend(self.entry, existing=True)
        with self.assertRaises(ValueError):
            self.amend(self.entry, observation=dict(self.obs, version="1.6"))

    def test_distinct_releases_require_scope(self):
        one = dict(self.entry, scope="analysis A")
        two = dict(self.entry, scope="analysis B", release="1.0", anchor="MaxQuant v1.0")
        self.assertEqual(self.amend(one, two), ("2.5.1.0 (analysis A), 1.0 (analysis B)", []))
        for pair in ((one, one), (self.entry, two), (one, dict(two, scope=""))):
            with self.assertRaises(ValueError):
                self.amend(*pair)

    def test_secondary_source_preserves_primary_blank(self):
        code = dict(self.entry, source_kind="author-code", source_file="code-1.txt",
                    source_url="https://raw.githubusercontent.com/name/project/" + "a" * 40 + "/run#L1")
        version, evidence = self.amend(code)
        self.assertEqual(version, "")
        self.assertEqual(evidence[0]["version"], "2.5.1.0")
        self.assertEqual(evidence[0]["evidence_type"], "author-code")
        for delta in [dict(source_kind="workflow"), dict(scope="uncertain"),
                      dict(source_url=code["source_url"].replace("a" * 40, "main"))]:
            with self.assertRaises(ValueError):
                self.amend(dict(code, **delta))

    def test_reviewed_transition_rejects_other_changes(self):
        check = runpy.run_path(str(ROOT / "omics-catalog/verify.py"))["check_retained"]
        old = dict(self.obs, observation_row="3", version_evidence="no-supplement",
                   project_status="missing", source_publication="", supplementary_url="")
        current = dict(old, observation_row="1", version="2.5.1.0")
        self.assertEqual(check([old], [current], {"P014"}, [self.entry]), [old])
        for delta in [dict(version="2.5"), dict(use_summary="Replaced"), dict(supplementary_url="unexpected")]:
            with self.assertRaises(AssertionError):
                check([old], [dict(current, **delta)], {"P014"}, [self.entry])
        with self.assertRaises(AssertionError):
            check([old], [current], {"P014"})


if __name__ == "__main__":
    unittest.main()
