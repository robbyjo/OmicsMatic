"""Regression tests for paper and tool rows after a catalog review."""
import unittest

from catalog_markdown_tables import MARKER, PAPER_HEADER, PLAN_HEADER, render_papers, render_plan


class CatalogMarkdownTablesTest(unittest.TestCase):
    def setUp(self):
        self.paper = {"paper_id": "P001", "tools": [
            {"tool_id": "meta", "tool": "Meta", "use_summary": "Selected |rg| > 0.7", "evidence_section": "Methods"}]}
        self.tool = {"id": "meta", "name": "Meta", "papers": ["P001"], "paper_count": 1,
                     "implementation_status": "missing", "implementation_scope": "Modes A|B"}
        self.plan = "Preamble\n\n" + PLAN_HEADER + "\n| --- | ---: | --- | --- |\n| Alias | 3 | old | old |\n\nNext steps.\n"

    def test_source_rows_replace_obsolete_names_and_preserve_prose(self):
        source = ("History\r\n\r\n## P001: Paper\r\n\r\n" + PAPER_HEADER +
                  "\r\n| --- | --- | --- |\r\n| Alias | old | old |\r\n\r\nXML checksum.\r\n")
        rendered = render_papers(source, [self.paper])
        self.assertIn("| Meta | Selected &#124;rg&#124; &gt; 0.7 | Methods |\r\n", rendered)
        self.assertEqual(1, rendered.count(MARKER))
        self.assertNotIn("Alias", rendered)
        self.assertTrue(rendered.startswith("History\r\n\r\n"))
        self.assertTrue(rendered.endswith("\r\n\r\nXML checksum.\r\n"))
        self.assertEqual(rendered, render_papers(rendered, [self.paper]))

    def test_plan_uses_current_membership_and_escapes_scope(self):
        rendered = render_plan(self.plan, [self.tool], [self.paper])
        self.assertIn("| Meta | 1 | missing | Modes A&#124;B |\n", rendered)
        self.assertNotIn("Alias", rendered)
        self.assertTrue(rendered.endswith("\n\nNext steps.\n"))
        with self.assertRaisesRegex(ValueError, "membership"):
            render_plan(self.plan, [dict(self.tool, paper_count=2)], [self.paper])


if __name__ == "__main__":
    unittest.main()
