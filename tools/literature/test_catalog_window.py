#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the December 21, 23, 24, 25 and 26 editions without downloading any literature."""
import csv
import io
import json
import unittest
from unittest.mock import patch
import zipfile

from roll_catalog import P155_MODELS, P155_OUTCOMES, verify_p155_calls, verify_p130_script
from roll_catalog import ROOT, P032_CALLS, P032_SCRIPTS, build, digest, edition_id, verify_article_anchors, verify_p032_scripts


class December26RevisionTwoTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261226-r2"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261226"

    def test_medaka_model_only_preserves_paper_versions_and_workflow_status(self):
        self.assertEqual("20261226-r2", edition_id(self.review))
        self.assertEqual("20261226", self.review["previous"])
        unchanged = ("papers.tsv", "tool-uses.tsv", "version-evidence.tsv")
        before = "../public-source-backlog-20261226.tsv"
        self.assertEqual({*unchanged, "implementation-status.tsv", before}, set(self.review["baseline"]))
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()), name)
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        for name in unchanged:
            self.assertEqual((self.previous / name).read_bytes(), current[name], name)
        self.assertEqual((self.previous / before).read_bytes(), current["../public-source-backlog-20261226-r2.tsv"])

        def labels(data):
            return {r["tool_id"]: r for r in csv.DictReader(io.StringIO(data.decode()), delimiter="\t")}

        old = labels((self.previous / "implementation-status.tsv").read_bytes())
        new = labels(current["implementation-status.tsv"])
        self.assertEqual("needs-project-review", old["review-medaka"]["project_status"])
        expected = dict(old["review-medaka"], project_status="native-subset-validated",
                        source_publication="published", public_source_url="https://github.com/robbyjo/OmicsMatic/"
                        "blob/main/src/main/java/org/jlinalg/cli/MedakaModel.java")
        self.assertEqual({**old, "review-medaka": expected}, new)
        self.assertEqual("needs-project-review", new["review-longread-umi"]["project_status"])
        tested = [row for row in new.values() if row["project_status"] in
                  {"native-subset-validated", "upstream-adapter-validated"}]
        self.assertEqual(955, len(tested))
        self.assertEqual(549, sum(r["project_status"] == "native-subset-validated" for r in tested))
        self.assertEqual(406, sum(r["project_status"] == "upstream-adapter-validated" for r in tested))
        self.assertEqual(4100, sum(int(r["observations"]) for r in tested))
        self.assertEqual(3699, sum(int(r["papers"]) for r in tested))

    def test_reject_unrelated_or_unspecified_model_qualification(self):
        item, = self.review["qualified_tools"]
        for change in ({"scope": "Consensus execution"}, {"tool_id": "review-longread-umi"},
                       {"project_status": "upstream-adapter-validated"},
                       {"implementation_source": "src/main/java/org/jlinalg/cli/Other.java"}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                build(self.previous, dict(self.review, qualified_tools=[{**item, **change}]))


class December26Test(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261226"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r16"

    def test_only_rerio_model_status_changes(self):
        self.assertEqual("20261226", edition_id(self.review))
        self.assertEqual("20261225-r16", self.review["previous"])
        unchanged = ("papers.tsv", "tool-uses.tsv", "version-evidence.tsv")
        before = "../public-source-backlog-20261225-r16.tsv"
        self.assertEqual({*unchanged, "implementation-status.tsv", before}, set(self.review["baseline"]))
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()), name)
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        for name in unchanged:
            self.assertEqual((self.previous / name).read_bytes(), current[name], name)
        self.assertEqual((self.previous / before).read_bytes(), current["../public-source-backlog-20261226.tsv"])

        def labels(data):
            return {r["tool_id"]: r for r in csv.DictReader(io.StringIO(data.decode()), delimiter="\t")}

        old = labels((self.previous / "implementation-status.tsv").read_bytes())
        new = labels(current["implementation-status.tsv"])
        self.assertEqual(1066, len(new))
        self.assertEqual("needs-project-review", old["review-rerio"]["project_status"])
        self.assertEqual("existing-adapter", old["guppy"]["project_status"])
        expected = dict(old["review-rerio"], project_status="native-subset-validated",
                        source_publication="published", public_source_url="https://github.com/robbyjo/OmicsMatic/"
                        "blob/main/src/main/java/org/jlinalg/cli/RerioModel.java")
        self.assertEqual({**old, "review-rerio": expected}, new)
        self.assertEqual(548, sum(x["project_status"] == "native-subset-validated" for x in new.values()))

    def test_reject_broader_or_unrelated_qualification(self):
        item, = self.review["qualified_tools"]
        for change in ({"scope": "Guppy execution"}, {"tool_id": "guppy"},
                       {"project_status": "upstream-adapter-validated"},
                       {"implementation_source": "src/main/java/org/jlinalg/cli/Other.java"}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                build(self.previous, dict(self.review, qualified_tools=[{**item, **change}]))


class December25RevisionSixteenTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r16"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r15"

    def test_p020_provider_adds_one_pair_without_changing_the_method_record(self):
        self.assertEqual("20261225-r16", edition_id(self.review))
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        self.assertEqual((ROOT / "public-source-backlog-20261225-r15.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r16.tsv"])

        def rows(name):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
            return list(csv.DictReader(io.StringIO(current[name].decode()), delimiter="\t"))

        uses = rows("tool-uses.tsv")
        self.assertEqual(4409, len(uses))
        self.assertEqual(3983, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual(("P020", "webgestalt", ""), tuple(uses[-1][k] for k in ("paper_id", "tool_id", "version")))
        self.assertEqual("Methods / Proteomics / body paragraph 46", uses[-1]["evidence_section"])
        self.assertEqual("gsea", uses[243]["tool_id"])
        self.assertIn("WebGestalt proteomic", uses[243]["use_summary"])
        tools = rows("implementation-status.tsv")
        self.assertEqual(1066, len(tools))
        self.assertEqual(("webgestalt", "WebGestalt", "native-subset-validated", "1", "1", "published"),
                         tuple(tools[-1][k] for k in ("tool_id", "tool", "project_status", "papers",
                                                       "observations", "source_publication")))
        self.assertTrue(tools[-1]["public_source_url"].endswith("/org/jlinalg/cli/WebGestalt.java"))

    def test_reject_foreign_versions_altered_ranking_and_duplicate_provider(self):
        item, = self.review["additional_uses"]
        for fields in ({"version": "3.18.1"}, {"version": "1.0.1"}, {"source_sha256": "0" * 64},
                       {"evidence_section": "Methods / Proteomics / body paragraph 45"},
                       {"use": item["use"].replace("by the P value", "by minus log10 P")}):
            with self.subTest(fields=fields), patch.dict(item, fields), self.assertRaises(ValueError):
                build(self.previous, self.review)
        with patch.dict(self.review, additional_uses=[item, dict(item, use=item["use"].upper())]):
            with self.assertRaises(ValueError):
                build(self.previous, self.review)

    def test_webgestalt_needs_the_signed_product_in_the_hallmarks_paragraph(self):
        item, = self.review["additional_uses"]
        data = ("<article><body>" + "<p/>" * 45 + "<p>GSEA analysis on Hallmarks from the "
                "community-contributed functional database WebGestalt</p></body></article>").encode()
        with self.assertRaises(ValueError):
            verify_article_anchors(data, item)


class December25RevisionFifteenTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r15"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r14"

    def test_one_plotting_role_across_figures(self):
        self.assertEqual("20261225-r15", edition_id(self.review))
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r14.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r15.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        self.assertTrue(current["tool-uses.tsv"].startswith((self.previous / "tool-uses.tsv").read_bytes()))

        def rows(name):
            return list(csv.DictReader(io.StringIO(current[name].decode()), delimiter="\t"))

        uses = rows("tool-uses.tsv")
        self.assertEqual(4408, len(uses))
        self.assertEqual(3982, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual(("P137", "jtools", ""), tuple(uses[-1][k] for k in ("paper_id", "tool_id", "version")))
        self.assertTrue(uses[-1]["evidence_section"].endswith("body paragraph 84"))
        self.assertEqual(167, len(rows("version-evidence.tsv")))
        tools = rows("implementation-status.tsv")
        self.assertEqual(1065, len(tools))
        self.assertTrue(current["implementation-status.tsv"].startswith(
            (self.previous / "implementation-status.tsv").read_bytes()))
        self.assertEqual(("jtools", "native-subset-validated", "1", "1"),
                         tuple(tools[-1][k] for k in ("tool_id", "project_status", "papers", "observations")))
        self.assertTrue(tools[-1]["public_source_url"].endswith("/org/jlinalg/cli/JtoolsCli.java"))

    def test_reject_inferred_release_wrong_figure_and_mislinked_source(self):
        item, = self.review["additional_uses"]
        for fields in ({"version": "4.4.2"}, {"use": item["use"].replace("10a", "10b")}):
            with patch.dict(item, fields), self.assertRaises(ValueError):
                build(self.previous, self.review)
        with patch.dict(self.review["p137_plot_script"], observation_row=4402), self.assertRaises(ValueError):
            build(self.previous, self.review)

    def test_require_both_article_and_script_details(self):
        from roll_catalog import verify_p137_plot_calls
        item, = self.review["additional_uses"]
        data = ("<article><body>" + "<p/>" * 83 +
                "<p>plot_summs function from the package jtools</p></body></article>").encode()
        with self.assertRaises(ValueError):
            verify_article_anchors(data, item)
        with self.assertRaises(ValueError):
            verify_p137_plot_calls(b"plot_summs(all.test.mv)\n" * 74)


class December25RevisionFourteenTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r14"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r13"

    def test_two_density_roles_and_one_new_pair(self):
        self.assertEqual("20261225-r14", edition_id(self.review))
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r13.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r14.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        self.assertTrue(current["tool-uses.tsv"].startswith((self.previous / "tool-uses.tsv").read_bytes()))

        def rows(name):
            return list(csv.DictReader(io.StringIO(current[name].decode()), delimiter="\t"))

        uses = rows("tool-uses.tsv")
        self.assertEqual(4407, len(uses))
        self.assertEqual(3981, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual([("P051", "review-mass", "7.3.61")] * 2,
                         [(r["paper_id"], r["tool_id"], r["version"]) for r in uses[-2:]])
        self.assertTrue(uses[-2]["evidence_section"].endswith("body paragraphs 91 and 92"))
        self.assertTrue(uses[-1]["evidence_section"].endswith("body paragraph 117"))
        self.assertEqual(167, len(rows("version-evidence.tsv")))
        tools = rows("implementation-status.tsv")
        self.assertEqual(1064, len(tools))
        previous = list(csv.DictReader(io.StringIO((self.previous / "implementation-status.tsv").read_text(
            encoding="utf8")), delimiter="\t"))
        mass, = [r for r in previous if r["tool_id"] == "review-mass"]
        mass.update(papers="4", observations="6")
        self.assertEqual(previous, tools)

    def test_reject_wrong_versions_and_misassigned_quantiles(self):
        display, core = self.review["additional_uses"]
        for item in (display, core):
            with patch.dict(item, version="7.3-61"), self.assertRaises(ValueError):
                build(self.previous, self.review)
        for item, original, changed in ((display, "approximately 85%", "exactly 85%"),
                                        (core, "strictly above", "at or above")):
            with patch.dict(item, use=item["use"].replace(original, changed)), self.assertRaises(ValueError):
                build(self.previous, self.review)
        with patch.dict(self.review, additional_uses=[core, display]), self.assertRaises(ValueError):
            build(self.previous, self.review)

    def test_density_anchors_require_both_display_paragraphs(self):
        display, core = self.review["additional_uses"]
        data = ("<article><body>" + "<p/>" * 90 +
                "<p>q15 quantile 85% of cells complete set of cells</p><p>MASS</p>" +
                "<p/>" * 24 + "<p>MASS kde2d UMAP</p></body></article>").encode()
        for item in (display, core):
            with self.assertRaises(ValueError):
                verify_article_anchors(data, item)


class December25RevisionThirteenTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r13"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r12"

    def test_three_new_roles_and_two_new_labels(self):
        self.assertEqual("20261225-r13", edition_id(self.review))
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r12.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r13.tsv"])
        self.assertEqual((self.previous / "papers.tsv").read_bytes(), current["papers.tsv"])
        for name in ("tool-uses.tsv", "version-evidence.tsv"):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))

        def rows(name):
            return list(csv.DictReader(io.StringIO(current[name].decode()), delimiter="\t"))

        uses = rows("tool-uses.tsv")
        self.assertEqual(4405, len(uses))
        self.assertEqual(3980, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual([56, 57, 57], [int(r["evidence_section"].split()[-1]) for r in uses[-3:]])
        self.assertEqual([("P128", "review-mass", "7.3-60"), ("P128", "gamm4", "0.2-6"),
                          ("P128", "ggeffects", "2.0.0")],
                         [(r["paper_id"], r["tool_id"], r["version"]) for r in uses[-3:]])
        citations = rows("version-evidence.tsv")
        self.assertEqual(167, len(citations))
        for n, citation in enumerate(citations[-3:], 4403):
            self.assertEqual(str(n), citation["observation_row"])
            for key in ("tool_id", "paper_id", "tool", "version"):
                self.assertEqual(uses[n - 1][key], citation[key])
            self.assertEqual("author-code", citation["evidence_type"])
            self.assertEqual("https://zenodo.org/records/20818015/files/README.md", citation["source_url"])
        tools = rows("implementation-status.tsv")
        self.assertEqual(1064, len(tools))
        self.assertEqual(545, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(406, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        mass, = [r for r in tools if r["tool_id"] == "review-mass"]
        self.assertEqual(("3", "4"), (mass["papers"], mass["observations"]))
        self.assertEqual(["gamm4", "ggeffects"], [r["tool_id"] for r in tools[-2:]])
        for tool in tools[-2:]:
            self.assertEqual("upstream-adapter-validated", tool["project_status"])
            self.assertEqual(("1", "1"), (tool["papers"], tool["observations"]))
            self.assertTrue(tool["public_source_url"].endswith("/StudyTrajectory.java"))

    def test_article_and_example_must_remain_distinct(self):
        item = self.review["additional_uses"][1]
        for original, changed in (("k=5", "k=4"), ("omits ancestry", "includes ancestry")):
            with patch.dict(item, use=item["use"].replace(original, changed)), self.assertRaises(ValueError):
                build(self.previous, self.review)
        for item in self.review["additional_uses"]:
            with patch.dict(item, version="4.4.2"), self.assertRaises(ValueError):
                build(self.previous, self.review)
        with patch.dict(self.review["p128_trajectory_example"], observation_rows=[4404, 4403, 4405]), \
                self.assertRaises(ValueError):
            build(self.previous, self.review)

    def test_article_and_release_need_specific_methods(self):
        from roll_catalog import verify_p128_example
        for item in self.review["additional_uses"]:
            n = int(item["evidence_section"].split()[-1])
            data = ("<article><body>" + "<p/>" * (n - 1) + "<p>MASS gamm4 ggeffects</p></body></article>").encode()
            with self.assertRaises(ValueError):
                verify_article_anchors(data, item)
        with self.assertRaises(ValueError):
            verify_p128_example(b"library(gamm4)\nlibrary(ggeffects)\n")
        with self.assertRaises(ValueError):
            verify_p128_example(b"library(gamm4)\n" * 475)


class December25RevisionTwelveTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r12"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r11"

    def test_native_regression_roles_and_version_link(self):
        self.assertEqual("20261225-r12", edition_id(self.review))
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r11.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r12.tsv"])
        self.assertEqual((self.previous / "papers.tsv").read_bytes(), current["papers.tsv"])

        def rows(name):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
            return list(csv.DictReader(io.StringIO(current[name].decode()), delimiter="\t"))

        uses = rows("tool-uses.tsv")
        self.assertEqual(4402, len(uses))
        self.assertEqual(3977, len({(u["paper_id"], u["tool_id"]) for u in uses}))
        self.assertEqual([("P128", "vgam", "1.1-6"), ("P137", "betareg", "")],
                         [(u["paper_id"], u["tool_id"], u["version"]) for u in uses[-2:]])
        self.assertEqual([56, 84], [int(u["evidence_section"].split()[-1]) for u in uses[-2:]])
        citations = rows("version-evidence.tsv")
        self.assertEqual(164, len(citations))
        self.assertEqual(("P128", "vgam", "4401", "1.1-6", "pdf-visual"),
                         tuple(citations[-1][k] for k in ("paper_id", "tool_id", "observation_row",
                                                         "version", "evidence_type")))
        self.assertTrue(citations[-1]["source_url"].endswith("/41588_2026_2722_MOESM2_ESM.pdf#page=1"))
        tools = rows("implementation-status.tsv")
        self.assertEqual(1062, len(tools))
        self.assertEqual(545, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        for tool, label in zip(tools[-2:], ("VGAM", "betareg")):
            self.assertEqual((label.lower(), label, "1", "1", "native-subset-validated", "published"),
                             tuple(tool[k] for k in ("tool_id", "tool", "papers", "observations",
                                                     "project_status", "source_publication")))
            self.assertTrue(tool["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/StudyRegressionCli.java"))

    def test_regression_provenance_disallows_runtime_substitution_and_wrong_model(self):
        items = self.review["additional_uses"]
        for i, field, value in [(0, "version", ""), (1, "version", "4.4.2"),
                                (1, "evidence_section", items[0]["evidence_section"]),
                                (1, "use", items[1]["use"].replace("proportional burden", "immune dN/dS")),
                                (0, "use", items[0]["use"].replace("multinomial logistic", "ordinal"))]:
            with self.subTest(i=i, field=field), patch.dict(items[i], {field: value}):
                with self.assertRaises(ValueError):
                    build(self.previous, self.review)
        with self.assertRaises(ValueError):
            build(self.previous, dict(self.review, additional_uses=items[:1]))
        with patch.dict(self.review["p137_regression_script"], observation_row=4401), self.assertRaises(ValueError):
            build(self.previous, self.review)
        form = self.review["study_regression_reporting_forms"][1]
        with patch.dict(form, observation_rows=[4402]), self.assertRaises(ValueError):
            build(self.previous, self.review)

    def test_regression_models_and_extrema_bound_to_their_sources(self):
        from roll_catalog import verify_p137_regression_calls
        for item in self.review["additional_uses"]:
            n = int(item["evidence_section"].split()[-1])
            data = ("<article><body>" + "<p/>" * (n - 1) + "<p>VGAM betareg</p></body></article>").encode()
            with self.subTest(paper=item["paper_id"]), self.assertRaisesRegex(ValueError, "Missing evidence"):
                verify_article_anchors(data, item)
        with self.assertRaisesRegex(ValueError, "Truncated"):
            verify_p137_regression_calls(b"betareg()")
        with self.assertRaisesRegex(ValueError, "burden models"):
            verify_p137_regression_calls(b"betareg()\n" * 454)


class December25RevisionElevenTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r11"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r10"

    def test_proportions_and_power_add_three_paper_tool_pairs_and_one_label(self):
        self.assertEqual("20261225-r11", edition_id(self.review))
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r10.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r11.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        self.assertTrue(current["tool-uses.tsv"].startswith((self.previous / "tool-uses.tsv").read_bytes()))

        def rows(data):
            return list(csv.DictReader(io.StringIO(data.decode()), delimiter="\t"))

        uses = rows(current["tool-uses.tsv"])
        self.assertEqual(4400, len(uses))
        self.assertEqual(3975, len({(u["paper_id"], u["tool_id"]) for u in uses}))
        self.assertEqual([("P011", "review-r-stats", "4.3.2"), ("P036", "review-r-stats", ""), ("P075", "pwr", "")],
                         [(u["paper_id"], u["tool_id"], u["version"]) for u in uses[-3:]])
        forms = self.review["proportion_power_reporting_forms"]
        self.assertEqual(4400, forms[-1]["role_observation_row"])
        self.assertEqual([2, 3], forms[-1]["role_pages"])
        self.assertFalse(any(f["release_anchor"] or f["observation_rows"] for f in forms))
        tools = rows(current["implementation-status.tsv"])
        self.assertEqual(1060, len(tools))
        self.assertEqual(543, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        previous = rows((self.previous / "implementation-status.tsv").read_bytes())
        stats = next(t for t in previous if t["tool_id"] == "review-r-stats")
        stats.update(papers="41", observations="63")
        self.assertEqual(previous, tools[:-1])
        self.assertEqual(("pwr", "pwr", "1", "1", "native-subset-validated", "published"),
                         tuple(tools[-1][k] for k in ("tool_id", "tool", "papers", "observations",
                                                    "project_status", "source_publication")))
        self.assertTrue(tools[-1]["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/PwrCli.java"))

    def test_reject_guessed_releases_swapped_roles_and_unlinked_power_form(self):
        items = self.review["additional_uses"]
        for i, field, value in [(0, "version", ""), (1, "version", "4.3.2"), (2, "version", "1.3-0"),
                                (1, "evidence_section", items[0]["evidence_section"]),
                                (1, "use", items[1]["use"].replace("prop.test", "binom.test")),
                                (2, "use", "A power calculation estimated sample sizes.")]:
            with self.subTest(i=i, field=field), patch.dict(items[i], {field: value}):
                with self.assertRaises(ValueError):
                    build(self.previous, self.review)
        with self.assertRaises(ValueError):
            build(self.previous, dict(self.review, additional_uses=items[:-1]))
        form = self.review["proportion_power_reporting_forms"][-1]
        with patch.dict(form, role_observation_row=4399), self.assertRaises(ValueError):
            build(self.previous, self.review)

    def test_package_name_alone_is_insufficient(self):
        for item in self.review["additional_uses"]:
            n = int(item["evidence_section"].split()[-1])
            data = ("<article><body>" + "<p/>" * (n - 1) + "<p>R pwr prop.test</p></body></article>").encode()
            with self.subTest(paper=item["paper_id"]), self.assertRaisesRegex(ValueError, "Missing evidence"):
                verify_article_anchors(data, item)


class December25RevisionTenTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r10"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r9"

    def test_parallel_dist_adds_four_roles_and_three_matching_versions(self):
        self.assertEqual("20261225-r10", edition_id(self.review))
        self.assertEqual(self.previous.name, "catalog-" + self.review["previous"])
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r9.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r10.tsv"])
        self.assertEqual((self.previous / "papers.tsv").read_bytes(), current["papers.tsv"])

        def rows(name):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
            return list(csv.DictReader(io.StringIO(current[name].decode()), delimiter="\t"))

        uses = rows("tool-uses.tsv")
        self.assertEqual(4397, len(uses))
        self.assertEqual(3972, len({(u["paper_id"], u["tool_id"]) for u in uses}))
        self.assertEqual([("P054", "0.2.6")] * 3 + [("P156", "")],
                         [(u["paper_id"], u["version"]) for u in uses[-4:]])
        self.assertEqual([69, 77, 92, 52], [int(u["evidence_section"].split()[-1]) for u in uses[-4:]])
        citations = rows("version-evidence.tsv")
        self.assertEqual(163, len(citations))
        self.assertEqual(["4394", "4395", "4396"], [c["observation_row"] for c in citations[-3:]])
        for citation in citations[-3:]:
            self.assertEqual(("P054", "paralleldist", "0.2.6", "pdf-visual"),
                             tuple(citation[k] for k in ("paper_id", "tool_id", "version", "evidence_type")))
            self.assertTrue(citation["source_url"].endswith("/41586_2025_9794_MOESM2_ESM.pdf#page=1"))
        tools = rows("implementation-status.tsv")
        self.assertEqual(1059, len(tools))
        self.assertEqual(542, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        self.assertEqual(("paralleldist", "parallelDist", "2", "4", "native-subset-validated", "published"),
                         tuple(tools[-1][k] for k in ("tool_id", "tool", "papers", "observations",
                                                    "project_status", "source_publication")))
        self.assertTrue(tools[-1]["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/ParallelDistCli.java"))

    def test_parallel_dist_keeps_roles_and_reported_runtime_distinct(self):
        items = self.review["additional_uses"]
        for i, field, value in [(0, "version", "0.2.4"), (1, "use", "Jaccard by another tool"),
                                (2, "evidence_section", items[0]["evidence_section"]), (3, "version", "4.2.2")]:
            with self.subTest(i=i, field=field), patch.dict(items[i], {field: value}):
                with self.assertRaises(ValueError):
                    build(self.previous, self.review)
        with self.assertRaises(ValueError):
            build(self.previous, dict(self.review, additional_uses=items[:-1]))
        form = self.review["paralleldist_reporting_forms"][0]
        with patch.dict(form, observation_rows=[4394, 4395, 4397]), self.assertRaises(ValueError):
            build(self.previous, self.review)

    def test_parallel_dist_source_checks_reject_other_methods(self):
        for item in self.review["additional_uses"]:
            n = int(item["evidence_section"].split()[-1])
            data = ("<article><body>" + "<p/>" * (n - 1) + "<p>parallelDist</p></body></article>").encode()
            with self.subTest(n=n), self.assertRaisesRegex(ValueError, "Missing evidence"):
                verify_article_anchors(data, item)


class December25RevisionNineTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r9"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r8"

    def test_two_new_packages_and_two_additional_survival_uses(self):
        self.assertEqual("20261225-r9", edition_id(self.review))
        self.assertEqual("20261225-r8", self.review["previous"])
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r8.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r9.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        self.assertTrue(current["tool-uses.tsv"].startswith((self.previous / "tool-uses.tsv").read_bytes()))
        uses = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4393, len(uses))
        self.assertEqual(3970, len({(u["paper_id"], u["tool_id"]) for u in uses}))
        self.assertEqual(["gamlss", "gamlss", "gamlss-cens", "review-survival", "review-survival"],
                         [u["tool_id"] for u in uses[-5:]])
        self.assertEqual([("P155", "", "released analysis code")] * 5,
                         [(u["paper_id"], u["version"], u["evidence_kind"]) for u in uses[-5:]])
        status = "implementation-status.tsv"
        previous = list(csv.DictReader(io.StringIO((self.previous / status).read_bytes().decode()), delimiter="\t"))
        tools = list(csv.DictReader(io.StringIO(current[status].decode()), delimiter="\t"))
        self.assertEqual(1058, len(tools))
        self.assertEqual(541, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        survival = next(t for t in previous if t["tool_id"] == "review-survival")
        self.assertEqual(("11", "15"), (survival["papers"], survival["observations"]))
        survival["observations"] = "17"
        self.assertEqual(previous, tools[:-2])
        for t, name, n in zip(tools[-2:], ("gamlss", "gamlss.cens"), ("2", "1")):
            self.assertEqual((name, "1", n), (t["tool"], t["papers"], t["observations"]))
            self.assertEqual("native-subset-validated", t["project_status"])
            self.assertEqual("published", t["source_publication"])
            self.assertTrue(t["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/GamlssCli.java"))

    def test_p155_package_roles_require_correct_locations_and_caption_distinctions(self):
        items = self.review["additional_uses"]
        for i, field, value in [(0, "use", "NBI"), (1, "version", "1.0"), (2, "tool_id", "gamlss"),
                                (3, "evidence_section", items[1]["evidence_section"]),
                                (4, "source_url", items[3]["source_url"]), (4, "use", "survdiff"),
                                (0, "source_file", "code/../Fig4b.r"), (1, "source_sha256", "a" * 64)]:
            records = items.copy()
            records[i] = dict(records[i], **{field: value})
            self.assertRaisesRegex(ValueError, "Incorrect P155", build, self.previous,
                                   dict(self.review, additional_uses=records))
        for records in (items[:-1], [], items[::-1]):
            self.assertRaisesRegex(ValueError, "Incorrect P155", build, self.previous,
                                   dict(self.review, additional_uses=records))
        self.assertRaisesRegex(ValueError, "P155 caption", build, self.previous,
                               dict(self.review, p155_captions={}))

    def test_p155_outcomes_require_executable_calls(self):
        for name, (_, calls) in P155_OUTCOMES.items():
            lines = [""] * max(calls)
            for number, tokens in calls.items():
                lines[number - 1] = " ".join(tokens)
            verify_p155_calls(name, "\n".join(lines).encode())
            for number in calls:
                changed = lines.copy()
                changed[number - 1] = "# " + changed[number - 1]
                self.assertRaisesRegex(ValueError, f"line {number}$", verify_p155_calls, name,
                                       "\n".join(changed).encode())


class December25RevisionEightTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r8"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r7"

    def test_psych_keeps_four_roles_and_two_reporting_forms(self):
        self.assertEqual("20261225-r8", edition_id(self.review))
        self.assertEqual("20261225-r7", self.review["previous"])
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r7.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r8.tsv"])
        self.assertEqual((self.previous / "papers.tsv").read_bytes(), current["papers.tsv"])
        for name in ("tool-uses.tsv", "implementation-status.tsv", "version-evidence.tsv"):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
        uses = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4388, len(uses))
        self.assertEqual(3968, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual([("P024", ""), ("P130", ""), ("P131", ""), ("P150", "2.1.9")],
                         [(u["paper_id"], u["version"]) for u in uses if u["tool_id"] == "psych"])
        citations = list(csv.DictReader(io.StringIO(current["version-evidence.tsv"].decode()), delimiter="\t"))
        self.assertEqual(160, len(citations))
        self.assertEqual([("P130", "4386", "2.3.3", "page=2"), ("P131", "4387", "2.4.6.26", "page=1")],
                         [(v["paper_id"], v["observation_row"], v["version"], v["source_url"].split("#")[-1])
                          for v in citations if v["tool_id"] == "psych" and v["evidence_type"] == "pdf-visual"])
        tools = list(csv.DictReader(io.StringIO(current["implementation-status.tsv"].decode()), delimiter="\t"))
        self.assertEqual(1056, len(tools))
        self.assertEqual(539, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        self.assertEqual(("psych", "4", "4"), tuple(tools[-1][k] for k in ("tool_id", "papers", "observations")))
        self.assertEqual("native-subset-validated", tools[-1]["project_status"])
        self.assertEqual("published", tools[-1]["source_publication"])
        self.assertTrue(tools[-1]["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/PsychCli.java"))

    def test_rejects_changed_psych_release_evidence(self):
        reports = self.review["psych_reporting_forms"]
        for key, value in [("release", "2.4.6"), ("location", "1"), ("paper_id", "P131")]:
            changed = [dict(reports[0], **{key: value}), reports[1]]
            self.assertRaisesRegex(ValueError, "psych source review", build, self.previous,
                                   dict(self.review, psych_reporting_forms=changed))
        records = list(self.review["additional_uses"])
        records[2] = dict(records[2], version="2.4.6.26")
        self.assertRaisesRegex(ValueError, "previously versioned", build, self.previous,
                               dict(self.review, additional_uses=records))

    def test_p130_script_requires_the_polychoric_call_and_heatmap_input(self):
        lines = [""] * 31
        lines[6] = "library(psych)"
        lines[15] = 'labels = c(' + ','.join(f'"trait{i}"' for i in range(11)) + ')'
        lines[18] = "setnames(pheno_pca, colnames(pheno_pca), labels)"
        lines[29] = "cors <- polychoric(pheno_pca)"
        lines[30] = "dendrogram <- pheatmap(cors$rho,"
        script = "\n".join(lines).encode()
        verify_p130_script(script)
        for term in (b"library(psych)", b'"trait8"', b"polychoric(", b"cors$rho"):
            self.assertRaisesRegex(ValueError, "P130", verify_p130_script, script.replace(term, b""))

    def test_psych_article_locations_and_operations(self):
        samples = [
            (95, "645 individuals AD contrast mediation ( psych ( cross-checked estimated coefficients mediation effects",
             "cross-checked"),
            (73, "polychoric correlations NPE pairs hierarchical clustering polycor 0.8-1 psych pheatmap 1.0.12",
             "psych"),
            (44, "LDSC covariance matrix ‘fa’ function ‘psych’ R package oblimin maximum likelihood "
                 "eigenvalues greater than one 0.30", "oblimin"),
            (57, "KMO test sampling adequacy R package psych v.2.1.9", "2.1.9"),
        ]
        for item, (paragraph, terms, marker) in zip(self.review["additional_uses"], samples):
            article = ("<article><body>" + "<p/>" * (paragraph - 1) + f"<p>{terms}</p></body></article>").encode()
            verify_article_anchors(article, item)
            self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors,
                                   article.replace(marker.encode(), b""), item)


class December25RevisionSevenTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r7"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r6"

    def test_nlme_adds_four_observations_to_one_paper(self):
        self.assertEqual("20261225-r7", edition_id(self.review))
        self.assertEqual("20261225-r6", self.review["previous"])
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r6.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r7.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        for name in ("tool-uses.tsv", "implementation-status.tsv"):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
        uses = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4384, len(uses))
        self.assertEqual(3964, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual([("P155", "nlme", "")] * 4,
                         [(r["paper_id"], r["tool_id"], r["version"]) for r in uses[-4:]])
        self.assertEqual(["article"] + ["released analysis code"] * 3, [r["evidence_kind"] for r in uses[-4:]])
        tools = list(csv.DictReader(io.StringIO(current["implementation-status.tsv"].decode()), delimiter="\t"))
        self.assertEqual(1055, len(tools))
        self.assertEqual(538, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        nlme = tools[-1]
        self.assertEqual(("nlme", "1", "4"), (nlme["tool_id"], nlme["papers"], nlme["observations"]))
        self.assertEqual("native-subset-validated", nlme["project_status"])
        self.assertEqual("published", nlme["source_publication"])
        self.assertTrue(nlme["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/NlmeCli.java"))

    def test_p155_preserves_article_and_code_locations(self):
        article, first, second, third = self.review["additional_uses"]
        data = (b"<article><body>" + b"<p/>" * 59 +
                b"<p>Figs. 2c and 4e function lme of the nlme R package left truncation "
                b"iterative bootstrap random slope model</p></body></article>")
        verify_article_anchors(data, article)
        for term in (b"2c", b"4e", b"nlme", b"bootstrap"):
            self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, data.replace(term, b""), article)
        for item, field, value in [(first, "evidence_section", "Fig2f.r#L25"),
                                   (second, "source_url", third["source_url"]),
                                   (third, "source_sha256", second["source_sha256"]),
                                   (second, "use", first["use"]), (article, "version", "unreported")]:
            records = [dict(r, **{field: value}) if r is item else r for r in self.review["additional_uses"]]
            self.assertRaises(ValueError, build, self.previous, dict(self.review, additional_uses=records))
        self.assertRaisesRegex(ValueError, "Incomplete", build, self.previous,
                               dict(self.review, additional_uses=[article, first, second]))

    def test_p155_expects_active_calls_at_the_reviewed_lines(self):
        for name, (_, _, _, calls) in P155_MODELS.items():
            lines = [""] * max(calls)
            lines[18] = "library(nlme)"
            for index, terms in calls.items():
                lines[index - 1] = " ".join(terms)
            verify_p155_calls(name, "\n".join(lines).encode())
            for number in (19, *calls):
                commented = lines.copy()
                commented[number - 1] = "# " + commented[number - 1]
                self.assertRaisesRegex(ValueError, f"line {number}", verify_p155_calls, name,
                                       "\n".join(commented).encode())


class December25RevisionSixTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r6"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r5"

    def test_epismoker_and_bacon_preserve_previous_rows_and_reported_versions(self):
        self.assertEqual("20261225-r6", edition_id(self.review))
        self.assertEqual("20261225-r5", self.review["previous"])
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r5.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r6.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        for name in ("tool-uses.tsv", "implementation-status.tsv"):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
        uses = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4380, len(uses))
        self.assertEqual(3963, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual([("P173", "epismoker", ""), ("P173", "bacon", "1.18.0"),
                          ("P238", "bacon", "")] + [("R024", "bacon", "")] * 3,
                         [(r["paper_id"], r["tool_id"], r["version"]) for r in uses[-6:]])
        tools = list(csv.DictReader(io.StringIO(current["implementation-status.tsv"].decode()), delimiter="\t"))
        self.assertEqual(1054, len(tools))
        self.assertEqual(537, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        for tool, row in zip(tools[-2:], [("epismoker", "1", "1", "EpismokerCli"),
                                          ("bacon", "3", "5", "BaconCli")]):
            self.assertEqual(row[:3], (tool["tool_id"], tool["papers"], tool["observations"]))
            self.assertEqual("native-subset-validated", tool["project_status"])
            self.assertEqual("published", tool["source_publication"])
            self.assertTrue(tool["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/" + row[3] + ".java"))

    def test_p173_and_p238_distinguish_scores_correction_and_comparison(self):
        smoke, correction, comparison = self.review["additional_uses"][:3]
        data = (b"<article><body>" + b"<p/>" * 11 +
                b"<p>EpiSmokEr R package smoking score (SSc) 187 CpG sites summed for each individual "
                b"fixed-effect covariates OSCA analysis six metabolic traits first 20 methylation-based "
                b"principal components inflation and bias DNAm-PC-adjusted models bacon package (v.1.18.0)</p>"
                b"</body></article>")
        for item, other, term in [(smoke, correction, b"SSc"), (correction, smoke, b"1.18.0")]:
            verify_article_anchors(data, item)
            changed = data.replace(term, b"")
            self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, changed, item)
            verify_article_anchors(changed, other)
        data = (b"<article><body>" + b"<p/>" * 34 +
                b"<p>BrainGVEX SpliTWAS and TWAS similar inflation values lambdaGC and bacon Figure 3A</p>"
                b"</body></article>")
        verify_article_anchors(data, comparison)
        self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors,
                               data.replace(b"lambdaGC", b""), comparison)

    def test_r024_maps_each_comparison_to_its_own_paragraph(self):
        roles = self.review["additional_uses"][3:]
        data = (b"<article><body>" + b"<p/>" * 81 +
                b"<p>variance-control approach against BACON 7,131 genes 580 metabolites 471 brain features "
                b"polygenic null target trait</p>" + b"<p/>" * 4 +
                b"<p>variance control BACON correction precision recall causal genes simulations</p>" + b"<p/>" * 4 +
                b"<p>real data variance control BACON adjustment TWAS results 110 traits</p></body></article>")
        for i, term in enumerate((b"polygenic null", b"recall", b"110 traits")):
            item = roles[i]
            verify_article_anchors(data, item)
            self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, data.replace(term, b""), item)
            other = roles[(i + 1) % 3]
            self.assertRaisesRegex(ValueError, "Incorrect article role", verify_article_anchors, data,
                                   dict(item, evidence_section=other["evidence_section"]))


class December25RevisionFiveTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r5"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r4"

    def test_p173_appends_the_pedigree_and_mixed_model_roles(self):
        self.assertEqual("20261225-r5", edition_id(self.review))
        self.assertEqual("20261225-r4", self.review["previous"])
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r4.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r5.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        for name in ("tool-uses.tsv", "implementation-status.tsv"):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
        uses = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4374, len(uses))
        self.assertEqual(3959, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual([("P173", "kinship2", "1.9.6"), ("P173", "coxme", "2.2.18.1")],
                         [(r["paper_id"], r["tool_id"], r["version"]) for r in uses[-2:]])
        tools = list(csv.DictReader(io.StringIO(current["implementation-status.tsv"].decode()), delimiter="\t"))
        self.assertEqual(1052, len(tools))
        self.assertEqual(535, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        self.assertEqual(["kinship2", "coxme"], [t["tool_id"] for t in tools[-2:]])
        for tool in tools[-2:]:
            self.assertEqual("native-subset-validated", tool["project_status"])
            self.assertEqual("published", tool["source_publication"])
            self.assertTrue(tool["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/FamilyFitCli.java"))

    def test_p173_roles_require_the_correct_release_and_evidence(self):
        kinship, coxme = self.review["additional_uses"]
        for name in ("source_file", "source_url", "source_sha256"):
            self.assertEqual(kinship[name], coxme[name])
        xml = (b"<article><body>" + b"<p/>" * 11 +
               b"<p>six metabolic traits age, age<sup>2</sup>, sex, and family structure "
               b"lmekin function coxme package [v.2.2.18.1 random effect kinship matrix kinship2 (v.1.9.6 "
               b"maternal and paternal identifiers 0.5 parent-offspring or sibling pairs "
               b"Residuals from the regression models</p></body></article>")
        for item, other, terms in [(kinship, coxme, (b"1.9.6", b"maternal", b"0.5")),
                                   (coxme, kinship, (b"2.2.18.1", b"lmekin", b"Residuals"))]:
            verify_article_anchors(xml, item)
            for term in terms:
                changed = xml.replace(term, b"")
                self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, changed, item)
                verify_article_anchors(changed, other)


class December25RevisionFourTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r4"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r3"

    def test_ipa_appends_six_observations_across_five_papers(self):
        self.assertEqual("20261225-r4", edition_id(self.review))
        self.assertEqual("20261225-r3", self.review["previous"])
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r3.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r4.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        for name in ("tool-uses.tsv", "implementation-status.tsv"):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
        uses = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4372, len(uses))
        self.assertEqual(3957, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual([("P007", ""), ("P007", "159584291 (6 May 2026)"), ("P014", ""),
                          ("P215", ""), ("P233", "01-22-01"), ("P239", "")],
                         [(r["paper_id"], r["version"]) for r in uses if r["tool_id"] == "ipa"])
        tools = list(csv.DictReader(io.StringIO(current["implementation-status.tsv"].decode()), delimiter="\t"))
        self.assertEqual(1050, len(tools))
        self.assertEqual(533, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        self.assertEqual("ipa", tools[-1]["tool_id"])
        self.assertEqual("native-subset-validated", tools[-1]["project_status"])
        self.assertEqual("published", tools[-1]["source_publication"])
        self.assertTrue(tools[-1]["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/IpaCli.java"))

    def test_p007_distinguishes_the_reporter_and_expression_analyses(self):
        first, second = self.review["additional_uses"][:2]
        for name in ("source_file", "source_url", "source_sha256"):
            self.assertEqual(first[name], second[name])
        data = (b"<article><body>" + b"<p/>" * 16 +
                b"<p>ingenuity pathway analysis (IPA) MPRA differentially active cCREs "
                b"genes associated with other active cCREs</p>" + b"<p/>" * 52 +
                b"<p>IPA enrichment analysis version 159584291, 6 May 2026 "
                b"4,463 human-derived differentially expressed genes fold change FDR-adjusted</p></body></article>")
        for item, other, term in ((first, second, b"MPRA"), (second, first, b"159584291")):
            verify_article_anchors(data, item)
            self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, data.replace(term, b""), item)
            self.assertRaisesRegex(ValueError, "Incorrect article role", verify_article_anchors, data,
                                   dict(item, evidence_section=other["evidence_section"]))

    def test_p215_requires_both_directions_in_addition_to_method(self):
        item = next(x for x in self.review["additional_uses"] if x["paper_id"] == "P215")
        data = (b"<article><body>" + b"<p/>" * 25 +
                b"<p>Ingenuity-Pathway Analysis Suite IPA</p>" + b"<p/>" * 16 +
                b"<p>differentially upregulated genes CSS cell lines at day 10 determined by IPA</p>"
                b"<p>differentially downregulated genes CSS cell lines at day 10 determined by IPA</p></body></article>")
        verify_article_anchors(data, item)
        for term in (b"Ingenuity", b"upregulated", b"downregulated"):
            self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, data.replace(term, b""), item)


class December25RevisionThreeTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r3"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225-r2"

    def test_pubchem_appends_two_roles_for_one_paper_tool_pair(self):
        self.assertEqual("20261225-r3", edition_id(self.review))
        self.assertEqual("20261225-r2", self.review["previous"])
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225-r2.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r3.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        for name in ("tool-uses.tsv", "implementation-status.tsv"):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
        uses = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4366, len(uses))
        self.assertEqual(3952, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual([("P014", "pubchem", "")] * 2,
                         [(r["paper_id"], r["tool_id"], r["version"]) for r in uses[-2:]])
        tools = list(csv.DictReader(io.StringIO(current["implementation-status.tsv"].decode()), delimiter="\t"))
        self.assertEqual(1049, len(tools))
        self.assertEqual(532, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        self.assertEqual("pubchem", tools[-1]["tool_id"])
        self.assertEqual("native-subset-validated", tools[-1]["project_status"])
        self.assertEqual("published", tools[-1]["source_publication"])
        self.assertTrue(tools[-1]["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/PubChemCli.java"))

    def test_each_pubchem_role_requires_its_own_paragraph_and_terms(self):
        first, second = self.review["additional_uses"]
        for name in ("source_file", "source_url", "source_sha256"):
            self.assertEqual(first[name], second[name])
        self.assertEqual("f882ef9d720a22791ba62c2084360a2f7881b9cb9ad8643f9db19020a52444a6", first["source_sha256"])
        data = (b"<article><body>" + b"<p/>" * 70 +
                b"<p>quality control PubChem formula, mass and compound name</p>" + b"<p/>" * 6 +
                b"<p>candidate sources Taxonomy section of PubChem PubChem ID 7470</p></body></article>")
        for item, other, term in ((first, second, b"formula"), (second, first, b"Taxonomy")):
            verify_article_anchors(data, item)
            self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, data.replace(term, b""), item)
            self.assertRaisesRegex(ValueError, "Incorrect article role", verify_article_anchors, data,
                                   dict(item, evidence_section=other["evidence_section"]))
            self.assertRaisesRegex(ValueError, "Incorrect article location", verify_article_anchors, data,
                                   dict(item, evidence_section="Methods / body paragraph 1"))

    def test_pubchem_cannot_duplicate_a_role_by_rewording_its_summary(self):
        first, _ = self.review["additional_uses"]
        duplicate = dict(first, use=first["use"] + " Another check.")
        self.assertRaisesRegex(ValueError, "Repeated article role", build, self.previous,
                               dict(self.review, additional_uses=[first, duplicate]))


class December25RevisionTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225-r2"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261225"

    def test_pam50_appends_one_role_without_changing_previous_rows(self):
        self.assertEqual("20261225-r2", edition_id(self.review))
        self.assertEqual("20261225", self.review["previous"])
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((ROOT / "public-source-backlog-20261225.tsv").read_bytes(),
                         current["../public-source-backlog-20261225-r2.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        for name in ("tool-uses.tsv", "implementation-status.tsv"):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
        uses = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4364, len(uses))
        self.assertEqual(3951, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual([("P042", "ic10", ""), ("P042", "genefu", "")],
                         [(r["paper_id"], r["tool_id"], r["version"]) for r in uses[-2:]])
        tools = list(csv.DictReader(io.StringIO(current["implementation-status.tsv"].decode()), delimiter="\t"))
        self.assertEqual(1048, len(tools))
        self.assertEqual(531, sum(t["project_status"] == "native-subset-validated" for t in tools))
        self.assertEqual("genefu", tools[-1]["tool_id"])
        self.assertEqual("native-subset-validated", tools[-1]["project_status"])
        self.assertEqual("published", tools[-1]["source_publication"])
        self.assertTrue(tools[-1]["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/GenefuCli.java"))

    def test_subtype_analyses_require_separate_paragraphs(self):
        item, = self.review["additional_uses"]
        prior, = json.loads((self.previous / "review.json").read_bytes())["additional_uses"]
        for name in ("source_file", "source_url", "source_sha256"):
            self.assertEqual(item[name], prior[name])
        data = (b"<article><body>" + b"<p/>" * 61 +
                b"<p>gene expression duplicates and missing values molecular.subtyping genefu PAM50 model five categories</p>"
                b"<p>IntClust ic10 R package default parameters log2 copy number ratios</p></body></article>")
        verify_article_anchors(data, item)
        verify_article_anchors(data, prior)
        for term in (b"genefu", b"PAM50 model", b"molecular.subtyping"):
            self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, data.replace(term, b""), item)
        self.assertRaisesRegex(ValueError, "Incorrect article location", verify_article_anchors, data,
                               dict(item, evidence_section=prior["evidence_section"]))


class December25Test(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261225"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261224-r2"

    def test_retains_old_observations_and_adds_one_distinct_label(self):
        self.assertEqual(["2023-12-25", "2026-12-25"], self.review["window"])
        self.assertEqual("20261224-r2", self.review["previous"])
        self.assertEqual("20261225", edition_id(self.review))
        self.assertEqual({"tool-uses.tsv", "papers.tsv", "implementation-status.tsv", "version-evidence.tsv",
                          "../public-source-backlog-20261224-r2.tsv"}, set(self.review["baseline"]))
        for name, sha in self.review["baseline"].items():
            self.assertEqual(sha, digest((self.previous / name).read_bytes()))
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data, name)
        self.assertEqual((self.previous / "../public-source-backlog-20261224-r2.tsv").read_bytes(),
                         current["../public-source-backlog-20261225.tsv"])
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        for name in ("tool-uses.tsv", "implementation-status.tsv"):
            self.assertTrue(current[name].startswith((self.previous / name).read_bytes()))
        uses = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4363, len(uses))
        self.assertEqual(3950, len({(r["paper_id"], r["tool_id"]) for r in uses}))
        self.assertEqual(("P042", "ic10", "iC10", ""), tuple(uses[-1][k] for k in ("paper_id", "tool_id", "tool", "version")))
        tools = list(csv.DictReader(io.StringIO(current["implementation-status.tsv"].decode()), delimiter="\t"))
        self.assertEqual(1047, len(tools))
        self.assertEqual(404, sum(t["project_status"] == "upstream-adapter-validated" for t in tools))
        self.assertEqual("ic10", tools[-1]["tool_id"])
        self.assertEqual("upstream-adapter-validated", tools[-1]["project_status"])
        self.assertEqual("published", tools[-1]["source_publication"])
        self.assertTrue(tools[-1]["public_source_url"].endswith("/src/main/java/org/jlinalg/cli/Ic10Cli.java"))

    def test_ic10_requires_input_and_settings_in_the_cited_paragraph(self):
        item, = self.review["additional_uses"]
        self.assertEqual("f0afc65188e9145ff67bf07b2368a662d51fa8661da21a7cad0ea07e94230c9d", item["source_sha256"])
        self.assertEqual("https://pmc-oa-opendata.s3.amazonaws.com/PMC12851938.1/PMC12851938.1.xml",
                         item["source_url"])
        data = (b"<article><body>" + b"<p/>" * 62 +
                b"<p>IntClust ic10 R package default parameters log<sub>2</sub> copy number ratios</p></body></article>")
        verify_article_anchors(data, item)
        for term in (b"ic10 R package", b"default parameters", b"copy number ratios"):
            self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, data.replace(term, b""), item)
        self.assertRaisesRegex(ValueError, "Incorrect article location", verify_article_anchors, data,
                               dict(item, evidence_section="Methods / body paragraph 62"))


class RevisionTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261224-r2"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261224"

    def test_reproduces_revision_without_renumbering_old_uses(self):
        current = build(self.previous, self.review)
        self.assertIn("../public-source-backlog-20261224-r2.tsv", current)
        for name, data in current.items():
            self.assertEqual((self.folder / name).read_bytes(), data)
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name])
        self.assertTrue(current["tool-uses.tsv"].startswith((self.previous / "tool-uses.tsv").read_bytes()))
        rows = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4362, len(rows))
        self.assertEqual(3949, len({(u["paper_id"], u["tool_id"]) for u in rows}))
        self.assertTrue(all(not u["version"] for u in rows[-5:]))

    def test_invalid_revision_or_parent(self):
        for rev in (0, -2, True, "2", 2.0, None):
            with self.subTest(rev=rev):
                self.assertRaisesRegex(ValueError, "Invalid catalog revision", edition_id, dict(self.review, revision=rev))
        self.assertRaisesRegex(ValueError, "preceding edition", edition_id, dict(self.review, revision=3))
        self.assertEqual("20261224-r3", edition_id(dict(self.review, revision=3, previous="20261224-r2")))

    def test_caption_requires_distinct_evidence_for_each_use(self):
        tsne, louvain = self.review["additional_uses"][-2:]
        data = b"<article><body>" + b"<p/>" * 19 + b"<p>t-SNE MILTON-derived FISs ICD10</p></body></article>"
        verify_article_anchors(data, tsne)
        self.assertRaisesRegex(ValueError, "Missing evidence", verify_article_anchors, data, louvain)
        verify_article_anchors(data.replace(b"ICD10", b"ICD10 Louvain"), louvain)
        for item in self.review["additional_uses"]:
            self.assertRaisesRegex(ValueError, "Incorrect article location", verify_article_anchors, data,
                                   dict(item, evidence_section="Methods / body paragraph 1"))


class WindowTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261221"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / ("catalog-" + self.review["previous"])
        self.first = self.review["added"][0]["paper"]

    def rebuild(self):
        return build(self.previous, self.review)

    def test_rebuild_all_tables_and_pdf_page_links(self):
        outputs = self.rebuild()
        for name, data in outputs.items():
            self.assertEqual(data, (self.folder / name).read_bytes(), name)
        observations = outputs["tool-uses.tsv"].decode().splitlines()
        for key, tool, page in (("R051", "loo", 9), ("R052", "review-r", 10)):
            matches = [r for r in observations if r.startswith(f"{key}\t{tool}\t") and
                       r.endswith(f"mmc1.pdf#page={page}") and f"supplement page {page}\t" in r]
            self.assertEqual(len(matches), 1)

    def test_p088_weight_inference_is_distinct_from_scoring(self):
        item = self.review["additional_uses"][0]
        self.review["additional_uses"] = [item]
        self.assertEqual((item["paper_id"], item["tool_id"], item["version"]), ("P088", "prscs", "2022-11"))
        self.assertEqual(item["evidence_section"], "Methods / PRS analyses / body paragraphs 58 and 61")
        self.assertIn("auto shrinkage", item["use"])
        self.assertIn("ldblk_ukbb_eur", item["use"])
        current = self.rebuild()
        self.review["additional_uses"] = []
        prior = self.rebuild()
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual(current[name], prior[name], name)
        existing = prior["tool-uses.tsv"]
        self.assertIn(b"P088\tplink2\t", existing)
        self.assertNotIn(b"P088\tprscs\t", existing)
        self.assertTrue(current["tool-uses.tsv"].startswith(existing))
        extra, = current["tool-uses.tsv"][len(existing):].splitlines()
        self.assertTrue(extra.startswith(b"P088\tprscs\tPRS-CS\t2022-11\t"))
        self.review["additional_uses"] = [dict(item, source_url=item["source_url"].replace(
            "PMC11631763", self.first["pmcid"]))]
        self.assertRaisesRegex(ValueError, "Source does not match P088", self.rebuild)

    def test_p144_mgatk_adds_one_primary_use_and_one_native_label(self):
        item = self.review["additional_uses"].pop()
        self.assertEqual((item["paper_id"], item["tool_id"], item["version"]), ("P144", "mgatk", "0.7.0"))
        self.assertTrue(item["evidence_section"].endswith(" / body paragraph 51"))
        for term in ("m.1227G>A", "masked reference", "alternate and reference reads", "26 to 249"):
            self.assertIn(term, item["use"])
        prior = self.rebuild()
        self.review["additional_uses"].append(item)
        current = self.rebuild()
        for name in ("papers.tsv", "version-evidence.tsv", "../public-source-backlog-20261221.tsv"):
            self.assertEqual(current[name], prior[name], name)
        existing = prior["tool-uses.tsv"]
        self.assertIn(b"P144\tcellranger\t", existing)
        self.assertNotIn(b"\tmgatk\t", existing)
        self.assertTrue(current["tool-uses.tsv"].startswith(existing))
        extra, = current["tool-uses.tsv"][len(existing):].splitlines()
        self.assertTrue(extra.startswith(b"P144\tmgatk\tmgatk\t0.7.0\t"))
        status = current["implementation-status.tsv"].splitlines()
        added, = [row for row in status if row.startswith(b"mgatk\t")]
        self.assertEqual(added, b"mgatk\tmgatk\tnative-subset-validated\t1\t1\tpublished\t"
                         b"https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/MgatkCli.java")
        self.assertEqual([row for row in status if row != added], prior["implementation-status.tsv"].splitlines())
        item["source_url"] = self.review["additional_uses"][0]["source_url"]
        self.assertRaisesRegex(ValueError, "Source does not match P144", self.rebuild)

    def test_retirement_is_date_bound(self):
        self.review["retired"].append("P022")
        self.assertRaisesRegex(ValueError, "Retirement list", self.rebuild)

    def test_scope_decision_required(self):
        self.review.pop("scope_exclusions")
        self.assertRaisesRegex(ValueError, "structural RNA", self.rebuild)

    def test_scope_cannot_reference_another_study(self):
        self.review["scope_exclusions"][0]["pmcid"] = self.first["pmcid"]
        self.assertRaisesRegex(ValueError, "Unlinked scope", self.rebuild)

    def test_duplicate_doi_is_case_insensitive(self):
        self.first["doi"] = self.review["added"][1]["paper"]["doi"].upper()
        self.assertRaisesRegex(ValueError, "Duplicate or missing doi", self.rebuild)

    def test_future_paper(self):
        self.first["first_publication_date"] = "2026-12-22"
        self.assertRaisesRegex(ValueError, "Out of window", self.rebuild)

    def test_empty_use(self):
        self.review["added"][0]["observations"][0]["use"] = "   "
        self.assertRaisesRegex(ValueError, "Incomplete or inconsistent use", self.rebuild)

    def test_distinct_genesis_labels(self):
        tool = next(x for x in self.review["new_tools"] if x["tool_id"] == "genesis-zhang")
        tool["tool_id"] = "genesis"
        self.assertRaisesRegex(ValueError, "Reused label", self.rebuild)

    def test_positive_page_required(self):
        self.review["added"][-1]["observations"][-1]["anchor"]["page"] = 0
        self.assertRaisesRegex(ValueError, "Invalid evidence location", self.rebuild)


class December23WindowTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261223"
        self.review = json.loads((self.folder / "review.json").read_bytes())
        self.previous = ROOT / "catalog-20261221"

    def test_exact_rebuild_and_study_turnover(self):
        rebuilt = build(self.previous, self.review)
        for name, data in rebuilt.items():
            self.assertEqual(data, (self.folder / name).read_bytes())
        self.assertEqual(["P172"], self.review["retired"])
        uses = rebuilt["tool-uses.tsv"].decode().splitlines()[1:]
        prior = (self.previous / "tool-uses.tsv").read_text(encoding="utf-8").splitlines()[1:]
        kept = [s for s in prior if not s.startswith("P172\t")]
        self.assertEqual(4328, len(kept))
        self.assertEqual(kept, uses[:len(kept)])
        self.assertEqual(["R053"] * 10 + ["P195"] + ["P032"] * 13, [row.split("\t")[0] for row in uses[len(kept):]])
        self.assertEqual(1, sum("mmc1.pdf#page=4" in s and "supplement page 4" in s for s in uses[len(kept):len(kept) + 10]))

    def test_p032_scripts_preserve_old_rows_and_update_only_usage_counts(self):
        current = build(self.previous, self.review)
        self.review["additional_uses"] = self.review["additional_uses"][:2]
        prior = build(self.previous, self.review)
        for name in ("papers.tsv", "version-evidence.tsv", "../public-source-backlog-20261223.tsv"):
            self.assertEqual(current[name], prior[name])
        prefix = prior["tool-uses.tsv"]
        self.assertEqual(digest(prefix), "963b75c566c38d7cd9601e135beafdf1deaf2f5ba92d03b51396b79b2efda52c")
        self.assertTrue(current["tool-uses.tsv"].startswith(prefix))
        tail = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))[4340:]
        expected = ["limma", "review-biocparallel", "review-ggrepel", "readxl", "dplyr", "tibble", "tidyr",
                    "readr", "deseq2", "rtracklayer", "enrichplot", "stringr"]
        self.assertEqual([r["tool_id"] for r in tail], expected)
        for r in tail:
            self.assertEqual((r["paper_id"], r["version"], r["evidence_kind"]),
                             ("P032", "", "released analysis code"))
            self.assertEqual(r["source_url"], "https://zenodo.org/records/13924126/files/Statistical_analyses.zip")
            self.assertRegex(r["evidence_section"], r"^Statistical_analyses/.+\.R#L\d+(,L\d+)*$")

        def statuses(data):
            stream = io.StringIO(data["implementation-status.tsv"].decode())
            return {r["tool_id"]: r for r in csv.DictReader(stream, delimiter="\t")}

        before, after = statuses(prior), statuses(current)
        self.assertEqual(after.keys() - before.keys(), {"enrichplot", "stringr"})
        for tool, row in before.items():
            if tool in expected:
                row["observations"] = str(int(row["observations"]) + 1)
                if tool not in ("deseq2", "rtracklayer"):
                    row["papers"] = str(int(row["papers"]) + 1)
            self.assertEqual(after[tool], row, tool)
        for tool in ("enrichplot", "stringr"):
            row = after[tool]
            self.assertEqual((row["papers"], row["observations"], row["project_status"], row["source_publication"]),
                             ("1", "1", "native-subset-validated", "published"))

    def test_reject_unlinked_p032_code_and_unreported_version(self):
        items = self.review["additional_uses"]
        for k, v in {"source_url": "https://zenodo.org/records/1/files/Statistical_analyses.zip",
                     "source_file": "P032-other.zip", "source_sha256": "0" * 64, "paper_id": "P195",
                     "evidence_kind": "article", "evidence_section": items[3]["evidence_section"],
                     "version": "1.32.0"}.items():
            with self.subTest(field=k):
                changed = items[:2] + [dict(items[2], **{k: v})] + items[3:]
                self.assertRaisesRegex(ValueError, "P032", build, self.previous,
                                       dict(self.review, additional_uses=changed))
        for changed in (items[:-1], items[:2] + items[2:][::-1]):
            self.assertRaisesRegex(ValueError, "P032 script review", build, self.previous,
                                   dict(self.review, additional_uses=changed))

    def test_p032_archive_requires_exact_member_digest_and_uncommented_call(self):
        def archive(name, script):
            buf = io.BytesIO()
            with zipfile.ZipFile(buf, "w") as z:
                z.writestr(name, script)
            return buf.getvalue()

        path = "Statistical_analyses/example.R"
        data = b"library(stringr)\nstr_extract(x, 'a')\n"
        payload = archive(path, data)
        scripts = {2: ("example.R", digest(data))}
        calls = {"stringr": (2, {2: "str_extract("}, {1: "library(stringr)"})}
        with patch.dict(P032_SCRIPTS, scripts, clear=True), patch.dict(P032_CALLS, calls, clear=True):
            verify_p032_scripts(payload)
            self.assertRaisesRegex(ValueError, "Missing or ambiguous", verify_p032_scripts, archive("wrong.R", data))
            self.assertRaisesRegex(ValueError, "Changed P032 script", verify_p032_scripts, archive(path, data + b"\n"))
            for changed in (b"library(stringr)\n# str_extract(x, 'a')", b"library(stringr)\n",
                            b"library(another)\nstr_extract(x, 'a')"):
                P032_SCRIPTS[2] = ("example.R", digest(changed))
                self.assertRaisesRegex(ValueError, "Missing P032 call or import", verify_p032_scripts,
                                       archive(path, changed))

    def test_p032_appends_one_versioned_pathfindr_use_after_snf(self):
        self.review["additional_uses"] = self.review["additional_uses"][:2]
        current = build(self.previous, self.review)
        item = self.review["additional_uses"].pop()
        self.assertEqual(("P032", "pathfindr", "1.6.4"), (item["paper_id"], item["tool_id"], item["version"]))
        self.assertEqual("44df1e91dbc025680203535757e487d29cfe251baab78512eeda7d08aa9c018a", item["source_sha256"])
        for term in ("KEGG", "Reactome", "GO-BP", "lowest P value", "visualization"):
            self.assertIn(term, item["use"])
        prior = build(self.previous, self.review)
        for name in ("papers.tsv", "version-evidence.tsv", "../public-source-backlog-20261223.tsv"):
            self.assertEqual(current[name], prior[name])
        self.assertIn(b"P032\tclusterprofiler\t", prior["tool-uses.tsv"])
        for name, prefix in (("tool-uses.tsv", b"P032\tpathfindr\tpathfindR\t1.6.4\t"),
                             ("implementation-status.tsv", b"pathfindr\tpathfindR\tnative-subset-validated\t1\t1\tpublished\t")):
            self.assertTrue(current[name].startswith(prior[name]))
            extra, = current[name][len(prior[name]):].splitlines()
            self.assertTrue(extra.startswith(prefix))
        self.assertTrue(extra.endswith(b"/org/jlinalg/enrichment/PathfindR.java"))
        self.review["additional_uses"].append(dict(item, source_url=item["source_url"].replace("PMC11754113", "PMC11639096")))
        self.assertRaisesRegex(ValueError, "Source does not match P032", build, self.previous, self.review)

    def test_p195_adds_one_native_label_and_keeps_the_umap_observation(self):
        self.review["additional_uses"] = self.review["additional_uses"][:1]
        current = build(self.previous, self.review)
        item, = self.review.pop("additional_uses")
        self.assertEqual((item["paper_id"], item["tool_id"], item["version"]), ("P195", "snftool", ""))
        self.assertEqual(item["source_sha256"], "f42adfaae63376a0e3e7dd8c67a92e4032fc806cb606803d4c5062dcff5715d9")
        self.assertIn("body paragraphs 15–17", item["evidence_section"])
        self.assertIn("document paragraphs 20–22", item["evidence_section"])
        for term in ("squared Euclidean", "Jaccard", "K = 20", "sigma = 0.3", "T = 16", "concordanceNetworkNMI"):
            self.assertIn(term, item["use"])
        prior = build(self.previous, self.review)
        for name in ("papers.tsv", "version-evidence.tsv", "../public-source-backlog-20261223.tsv"):
            self.assertEqual(current[name], prior[name])
        self.assertIn(b"P195\tumap\t", prior["tool-uses.tsv"])
        for name, prefix in (("tool-uses.tsv", b"P195\tsnftool\tSNFtool\t\t"),
                             ("implementation-status.tsv", b"snftool\tSNFtool\tnative-subset-validated\t1\t1\tpublished\t")):
            self.assertTrue(current[name].startswith(prior[name]))
            extra, = current[name][len(prior[name]):].splitlines()
            self.assertTrue(extra.startswith(prefix))
        self.assertTrue(extra.endswith(b"/org/jlinalg/cli/SnfCli.java"))

    def test_reject_p195_source_mismatch_or_duplicate_observation(self):
        item = self.review["additional_uses"][0]
        self.review["additional_uses"] = [dict(item, source_url=item["source_url"].replace("PMC11639096", "PMC12256824"))]
        self.assertRaisesRegex(ValueError, "Source does not match P195", build, self.previous, self.review)
        self.review["additional_uses"] = [item, dict(item, use=item["use"].upper())]
        self.assertRaisesRegex(ValueError, "Duplicate additional use", build, self.previous, self.review)

    def test_unapproved_retirement(self):
        self.review["retired"].append("P072")
        self.assertRaisesRegex(ValueError, "Retirement list", build, self.previous, self.review)

    def test_reject_duplicate_article_identifier(self):
        earlier = (self.previous / "papers.tsv").read_text(encoding="utf-8").splitlines()
        first_doi = earlier[1].split("\t")[earlier[0].split("\t").index("doi")]
        self.review["added"][0]["paper"]["doi"] = first_doi
        self.assertRaisesRegex(ValueError, "Duplicate or missing doi", build, self.previous, self.review)

    def test_reject_invalid_supplement_location(self):
        item, = [o for o in self.review["added"][0]["observations"] if o["anchor"]["section"] == "supplement"]
        item["anchor"]["page"] = 0
        self.assertRaisesRegex(ValueError, "Invalid evidence location", build, self.previous, self.review)


class December24WindowTest(unittest.TestCase):
    def setUp(self):
        self.folder = ROOT / "catalog-20261224"
        self.previous = ROOT / "catalog-20261223"
        self.review = json.loads((self.folder / "review.json").read_bytes())

    def test_exact_rebuild_without_study_turnover_or_release_changes(self):
        self.assertEqual("20261223", self.review["previous"])
        self.assertEqual(["2023-12-24", "2026-12-24"], self.review["window"])
        self.assertEqual([], self.review["retired"])
        self.assertEqual([], self.review["added"])
        for name, checksum in self.review["baseline"].items():
            self.assertEqual(checksum, digest((self.previous / name).read_bytes()), name)
        current = build(self.previous, self.review)
        for name, data in current.items():
            self.assertEqual(data, (self.folder / name).read_bytes(), name)
        for name in ("papers.tsv", "version-evidence.tsv"):
            self.assertEqual((self.previous / name).read_bytes(), current[name], name)
        self.assertEqual((ROOT / "public-source-backlog-20261223.tsv").read_bytes(),
                         current["../public-source-backlog-20261224.tsv"])
        self.assertEqual(250, len(current["papers.tsv"].splitlines()) - 1)

    def test_unversioned_aouprs_and_siri_preserve_hail_and_star(self):
        tool, siri, mes = self.review["new_tools"]
        item, retention, *splice = self.review["additional_uses"]
        source = "https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/AouPrsCli.java"
        self.assertEqual(dict(tool_id="aouprs", tool="AoUPRS", project_status="native-subset-validated",
                              source_publication="published", public_source_url=source), tool)
        self.assertEqual(("P191", "aouprs", "", "article"),
                         (item["paper_id"], item["tool_id"], item["version"], item["evidence_kind"]))
        self.assertTrue(item["evidence_section"].endswith("PGS calculation / body paragraph 14"))
        self.assertEqual("P191.xml", item["source_file"])
        self.assertEqual("https://pmc-oa-opendata.s3.amazonaws.com/PMC13384252.2/PMC13384252.2.xml", item["source_url"])
        self.assertEqual("96a1c141fa2f7cf63772f032d05ad87481bacdd79ead0b9c3ecdbcb7236f61ad", item["source_sha256"])
        for term in ("raw polygenic scores", "eMERGE", "GRCh38"):
            self.assertIn(term, item["use"])

        current = build(self.previous, self.review)
        prior = (self.previous / "tool-uses.tsv").read_bytes()
        self.assertIn(b"P191\thail\tHail\t0.2.130\t", prior)
        use = "\t".join(("P191", "aouprs", "AoUPRS", "", item["use"], "article",
                         item["evidence_section"], item["source_url"]))
        siri_source = "https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/SiriCli.java"
        self.assertEqual(dict(tool_id="siri", tool="SIRI", project_status="native-subset-validated",
                              source_publication="published", public_source_url=siri_source), siri)
        self.assertEqual(("P193", "siri", "", "article"),
                         (retention["paper_id"], retention["tool_id"], retention["version"], retention["evidence_kind"]))
        self.assertEqual("P193.xml", retention["source_file"])
        self.assertEqual("https://pmc-oa-opendata.s3.amazonaws.com/PMC12808957.1/PMC12808957.1.xml", retention["source_url"])
        self.assertEqual("c6ed664e11e3e118dd8eda5db826ca7afe87613dce0cce6817700881f7839708", retention["source_sha256"])
        self.assertIn("body paragraphs 6, 7 and 13", retention["evidence_section"])
        for term in ("GTEx v8", "Ensembl 87", "U introns", "merging replicates"):
            self.assertIn(term, retention["use"])
        self.assertIn(b"P193\tstar\tSTAR\t2.7.0d\t", prior)
        second = "\t".join(("P193", "siri", "SIRI", "", retention["use"], "article",
                            retention["evidence_section"], retention["source_url"]))
        mes_source = "https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/org/jlinalg/cli/MaxEntScanCli.java"
        self.assertEqual(dict(tool_id="maxentscan", tool="MaxEntScan", project_status="native-subset-validated",
                              source_publication="published", public_source_url=mes_source), mes)
        self.assertEqual(["P175", "P193", "P206"], [r["paper_id"] for r in splice])
        tail = [use, second]
        for r, term in zip(splice, ("VEP", "rs2335521", "SpliceAI")):
            self.assertIn(term, r["use"])
            self.assertEqual(r["paper_id"] + ".xml", r["source_file"])
            tail.append("\t".join((r["paper_id"], "maxentscan", "MaxEntScan", "", r["use"], "article",
                                   r["evidence_section"], r["source_url"])))
        self.assertEqual(prior + ("\n".join(tail) + "\n").encode(), current["tool-uses.tsv"])
        status = (self.previous / "implementation-status.tsv").read_bytes()
        added = f"aouprs\tAoUPRS\tnative-subset-validated\t1\t1\tpublished\t{source}\n".encode()
        added += f"siri\tSIRI\tnative-subset-validated\t1\t1\tpublished\t{siri_source}\n".encode()
        added += f"maxentscan\tMaxEntScan\tnative-subset-validated\t3\t3\tpublished\t{mes_source}\n".encode()
        qualification, graftm = self.review["qualified_tools"]
        path = "src/main/java/org/jlinalg/cli/VinaCli.java"
        self.assertEqual("autodock", qualification["tool_id"])
        self.assertEqual("upstream-adapter-validated", qualification["project_status"])
        self.assertEqual(path, qualification["implementation_source"])
        for term in ("P006", "Vina 1.1.2", "O75386, v6", "CID 9903", "poses were unavailable"):
            self.assertIn(term, qualification["scope"])
        pending = b"autodock\tAutoDock Vina\tmissing\t1\t1\t\t-\n"
        tested = (b"autodock\tAutoDock Vina\tupstream-adapter-validated\t1\t1\tpublished\t"
                  b"https://github.com/robbyjo/OmicsMatic/blob/main/" + path.encode() + b"\n")
        self.assertEqual(1, status.count(pending))
        status = status.replace(pending, tested)
        path = "src/main/java/org/jlinalg/cli/GraftMCli.java"
        self.assertEqual("graftm", graftm["tool_id"])
        self.assertEqual("native-subset-validated", graftm["project_status"])
        self.assertEqual(path, graftm["implementation_source"])
        for term in ("GraftM 0.14", "classified placement JSON", "taxonomy table", "published counts separately",
                     "P054 reproduction remains pending"):
            self.assertIn(term, graftm["scope"])
        pending = b"graftm\tGraftM\tmissing\t1\t1\t\t-\n"
        tested = (b"graftm\tGraftM\tnative-subset-validated\t1\t1\tpublished\t"
                  b"https://github.com/robbyjo/OmicsMatic/blob/main/" + path.encode() + b"\n")
        self.assertEqual(1, status.count(pending))
        self.assertEqual(status.replace(pending, tested) + added, current["implementation-status.tsv"])
        rows = list(csv.DictReader(io.StringIO(current["tool-uses.tsv"].decode()), delimiter="\t"))
        self.assertEqual(4357, len(rows))
        self.assertEqual(3945, len({(row["paper_id"], row["tool_id"]) for row in rows}))
        self.assertEqual(1046, len(current["implementation-status.tsv"].splitlines()) - 1)

    def test_p193_splice_score_and_retention_share_a_single_source(self):
        items = self.review["additional_uses"]
        retention, score = items[1], items[3]
        for key in ("source_file", "source_url", "source_sha256"):
            self.assertEqual(retention[key], score[key])
        items[3] = dict(score, source_sha256="0" * 64)
        self.assertRaisesRegex(ValueError, "Conflicting primary source P193.xml", build, self.previous, self.review)
        items[3] = score
        items.append(dict(score, use=score["use"].upper()))
        self.assertRaisesRegex(ValueError, "Duplicate additional use P193/maxentscan", build, self.previous, self.review)

    def test_p193_splice_scoring_needs_both_method_and_reported_example(self):
        score = self.review["additional_uses"][3]
        rows = ["<p/>"] * 23
        rows[9] = "<p><italic>MaxEntScan</italic></p>"
        rows[22] = "<p>rs2335521 XAB2 MaxEnt 6.75 2.99</p>"
        xml = ("<article><body><sec>" + "".join(rows) + "</sec></body></article>").encode()
        verify_article_anchors(xml, score)
        for term, number in ((b"MaxEntScan", 10), (b"rs2335521", 23), (b"2.99", 23)):
            with self.subTest(term=term):
                self.assertRaisesRegex(ValueError, "paragraph " + str(number), verify_article_anchors,
                                       xml.replace(term, b""), score)
        wrong = dict(score, evidence_section=score["evidence_section"].replace("10 and 23", "9 and 23"))
        self.assertRaisesRegex(ValueError, "Incorrect article location", verify_article_anchors, xml, wrong)

    def test_reject_wrong_p193_article_or_duplicate_retention_use(self):
        scoring, retention = self.review["additional_uses"][:2]
        wrong = retention["source_url"].replace("PMC12808957", "PMC13384252")
        self.review["additional_uses"] = [scoring, dict(retention, source_url=wrong)]
        self.assertRaisesRegex(ValueError, "Source does not match P193", build, self.previous, self.review)
        self.review["additional_uses"] = [scoring, retention, dict(retention, use=retention["use"].upper())]
        self.assertRaisesRegex(ValueError, "Duplicate additional use P193/siri", build, self.previous, self.review)

    def test_reject_wrong_p191_article_or_duplicate_scoring_use(self):
        item = self.review["additional_uses"][0]
        wrong = item["source_url"].replace("PMC13384252", "PMC11639096")
        self.review["additional_uses"] = [dict(item, source_url=wrong)]
        self.assertRaisesRegex(ValueError, "Source does not match P191", build, self.previous, self.review)
        self.review["additional_uses"] = [item, dict(item, use=item["use"].upper())]
        self.assertRaisesRegex(ValueError, "Duplicate additional use P191/aouprs", build, self.previous, self.review)


if __name__ == "__main__":
    unittest.main()
