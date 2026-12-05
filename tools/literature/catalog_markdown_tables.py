"""Check or rebuild the two public Markdown tables from the canonical catalog JSON."""
import argparse
from collections import defaultdict
import html
import json
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
DATA = "docs/literature/omics-2023-2026"
CATALOG = DATA + "/catalog.md"
PLAN = DATA + "/implementation-plan.md"
SUMS = DATA + "/SHA256SUMS"
MARKER = "<!-- catalog-tables-from-json -->"
PAPER_HEADING = re.compile(r"(?m)^## (P\d{3}): ")
PAPER_HEADER = "| Tool | How used | Evidence location |"
PLAN_HEADER = "| Tool | Papers | Current implementation | Scope and remaining work |"


def render_cell(value):
    text = str(value)
    if not text.strip() or "\n" in text or "\r" in text:
        raise ValueError("Expected a nonempty, single-line catalog field")
    # Entity encoding keeps absolute values, alternatives and inequalities in one cell.
    return html.escape(text, quote=False).replace("|", "&#124;")


def replace_rows(section, header, delimiter, rows):
    pattern = (r"(?m)^(?P<head>" + re.escape(header) + r"\r?\n" + re.escape(delimiter) +
               r"(?P<eol>\r?\n))(?P<rows>(?:^\| [^\r\n]*\|(?:\r?\n|\Z))+)")
    matches = list(re.finditer(pattern, section))
    if len(matches) != 1:
        raise ValueError("Expected one contiguous table under " + header)
    match = matches[0]
    eol = match["eol"]
    body = eol.join("| " + " | ".join(render_cell(v) for v in row) + " |" for row in rows)
    if not body:
        raise ValueError("An empty table requires an explicit display decision")
    if match["rows"].endswith("\n"):
        body += eol
    return section[:match.start("rows")] + body + section[match.end("rows"):]


def render_papers(markdown, papers):
    headings = list(PAPER_HEADING.finditer(markdown))
    if [m[1] for m in headings] != [paper["paper_id"] for paper in papers] or not headings:
        raise ValueError("Paper sections differ from the canonical article sequence")
    intro = markdown[:headings[0].start()]
    if MARKER not in intro:
        intro += MARKER + "\n\n"
    if intro.count(MARKER) != 1:
        raise ValueError("Repeated canonical table marker")
    sections = [intro]
    for i, (heading, paper) in enumerate(zip(headings, papers)):
        stop = headings[i + 1].start() if i + 1 < len(headings) else len(markdown)
        section = markdown[heading.start():stop]
        uses = sorted(paper["tools"], key=lambda use: (use["tool"].casefold(), use["tool_id"]))
        rows = [(use["tool"], use["use_summary"], use["evidence_section"]) for use in uses]
        sections.append(replace_rows(section, PAPER_HEADER, "| --- | --- | --- |", rows))
    return "".join(sections)


def render_plan(markdown, tools, papers):
    observed = defaultdict(set)
    names = {}
    for paper in papers:
        for use in paper["tools"]:
            key = use["tool_id"]
            if paper["paper_id"] in observed[key]:
                raise ValueError("Duplicate observation for " + key)
            if names.setdefault(key, use["tool"]) != use["tool"]:
                raise ValueError("Inconsistent paper display name for " + key)
            observed[key].add(paper["paper_id"])
    if len(tools) != len(observed) or {t["id"] for t in tools} != observed.keys():
        raise ValueError("Inventory differs from observed software")
    for tool in tools:
        members = observed[tool["id"]]
        if (set(tool["papers"]) != members or tool["paper_count"] != len(members) or
                len(tool["papers"]) != len(members) or names[tool["id"]] != tool["name"]):
            raise ValueError("Inventory membership or display name differs for " + tool["id"])
    ordered = sorted(tools, key=lambda t: (-t["paper_count"], t["name"].casefold(), t["id"]))
    rows = [(t["name"], t["paper_count"], t["implementation_status"], t["implementation_scope"]) for t in ordered]
    return replace_rows(markdown, PLAN_HEADER, "| --- | ---: | --- | --- |", rows)


def main():
    from illumina_study_catalog import update_checksums
    from paper_role_publication import update_outputs

    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    papers = json.loads((ROOT / DATA / "papers.json").read_bytes())
    tools = json.loads((ROOT / DATA / "tool-inventory.json").read_bytes())
    before = {p: (ROOT / p).read_bytes() for p in (CATALOG, PLAN, SUMS)}
    after = {CATALOG: render_papers(before[CATALOG].decode(), papers).encode(),
             PLAN: render_plan(before[PLAN].decode(), tools, papers).encode()}
    update_checksums(before, after)
    update_outputs(ROOT, DATA, SUMS, before, after, args.apply)
    print(f"{len(papers)} papers, {sum(len(p['tools']) for p in papers)} paper rows, {len(tools)} inventory rows verified")


if __name__ == "__main__":
    main()
