#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Check the December 21 and 23 editions without downloading any literature."""
import json
import unittest

from roll_catalog import ROOT, build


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
        self.assertEqual(["R053"] * 10 + ["P195", "P032"], [row.split("\t")[0] for row in uses[len(kept):]])
        self.assertEqual(1, sum("mmc1.pdf#page=4" in s and "supplement page 4" in s for s in uses[len(kept):len(kept) + 10]))

    def test_p032_appends_one_versioned_pathfindr_use_after_snf(self):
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


if __name__ == "__main__":
    unittest.main()
