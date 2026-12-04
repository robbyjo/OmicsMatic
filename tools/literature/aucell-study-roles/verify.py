"""Rebuild and verify the primary-source AUCell role census without modifying the shared catalog."""
import argparse
import copy
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(HERE.parent))
from illumina_study_catalog import paragraphs, review_uses, verify_roles

TOOL = "aucell"
PATTERN = re.compile(r"(?<![A-Za-z0-9])AUCell(?![A-Za-z0-9])", re.IGNORECASE)
SOURCE_PATH = "docs/literature/aucell-study-roles/SOURCE-ROLES.json"
PAPERS = ROOT / "docs/literature/omics-2023-2026/papers.json"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def wording(element):
    return " ".join("".join(element.itertext()).split()) if element is not None else ""


def primary_references(article, numbers):
    result = []
    for number in numbers:
        ref = next(n for n in article.findall(".//ref-list/ref")
                   if (n.findtext("label") or "").rstrip(".") == str(number))
        ids = {}
        for n in ref.findall(".//pub-id"):
            if n.get("pub-id-type") and n.text:
                ids[n.get("pub-id-type")] = n.text.strip()
        text = wording(ref)
        if "doi" not in ids:
            match = re.search(r"\b10\.\d{4,9}/[^\s,;]+", text, re.IGNORECASE)
            if match:
                ids["doi"] = match[0].rstrip(".")
        # Some publisher entries supply only an unstructured citation.
        result.append(dict(reference_number=number, jats_id=ref.get("id"),
                           title=wording(ref.find(".//article-title")) or None,
                           source_citation=text if not ids else None,
                           source_identifiers=ids, citation_text_sha256=sha(text.encode())))
    return result


def other_contexts(article):
    results = []
    for tag in ("fig", "table-wrap", "notes"):
        for node in article.iter(tag):
            if tag == "notes":
                parents = {child: parent for parent in article.iter() for child in parent}
                if any(parent.tag == "notes" for parent in ancestry(node, parents)):
                    continue
                content = node
            else:
                content = node.find("caption")
            text = wording(content)
            if PATTERN.search(text):
                results.append(dict(element=tag, jats_id=node.get("id"), label=wording(node.find("label")) or
                                    wording(node.find("title")) or None, text_sha256=sha(text.encode()),
                                    matched_text=PATTERN.search(text)[0]))
    return results


def ancestry(node, parents):
    while node in parents:
        node = parents[node]
        yield node


def build(cache):
    specs = json.loads((HERE / "roles.json").read_bytes())
    papers = json.loads(PAPERS.read_bytes())
    records = {}
    anchor_count = 0
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert sha(raw) == paper["xml_sha256"], paper["paper_id"]
        article = ET.fromstring(raw)
        rows = list(paragraphs(article))
        named = [dict(paragraph_index=row["paragraph_index"], section=row["section"],
                      paragraph_sha256=sha(row["text"].encode()), matched_text=match[0])
                 for row in rows if (match := PATTERN.search(row["match_text"]))]
        extra = other_contexts(article)
        if not named:
            if extra:
                raise ValueError("Additional caption/back-matter-only AUCell candidate: " + paper["paper_id"])
            continue
        pid = paper["paper_id"]
        settings = specs[pid]
        selected = next(u for u in paper["tools"] if u["tool_id"] == TOOL)
        ledger_anchor = next(a for a in named if a["paragraph_sha256"] == selected["evidence_paragraph_sha256"])
        assert ledger_anchor["paragraph_index"] == settings["primary"], pid
        assert {str(a["paragraph_index"]) for a in named} == set(settings["contexts"]), pid
        fulltext = wording(article)
        for identifier, _ in settings["ids"]:
            assert identifier in fulltext, (pid, identifier)
        result = {k: settings[k] for k in ("role", "use_summary", "scope", "input", "output")}
        result.update(association="reported_method", implementation_context=settings["kind"],
                      primary_paragraph_index=settings["primary"], version_reported=selected.get("version_reported_near_name"),
                      version_by_passage=settings["versions"], contexts_by_paragraph=settings["contexts"],
                      doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                      named_paragraphs=named, additional_named_elements=extra,
                      reference_ids=[dict(identifier=v, role=note) for v, note in settings["ids"]],
                      primary_citations=primary_references(article, settings["refnums"]))
        records[pid] = result
        anchor_count += len(named)
    assert len(papers) == 250 and records.keys() == specs.keys()
    source = dict(checked_papers=len(papers), matched_studies=len(records), named_paragraphs=anchor_count,
                  scope="Curation of existing AUCell observations. It confers no broader implementation or paper-reproduction credit.",
                  version_policy="version_reported follows the selected catalog anchor. version_by_passage distinguishes parent workflow versions, separate methods, and software inventories.",
                  roles={TOOL:records})
    verify_roles(papers, cache, source, {TOOL:PATTERN})
    # Exercise the existing review renderer in memory. Do not write into the production reviews.
    preview = {"reviews":[]}
    rendered = review_uses(copy.deepcopy(papers), preview, TOOL, records, SOURCE_PATH)
    assert set(rendered) == set(specs) and len(preview["reviews"]) == len(specs)
    return source


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml", type=Path, required=True, help="Directory holding the 250 pinned .xml.gz articles")
    parser.add_argument("--write", action="store_true", help="Write the verified role record; default verifies existing bytes")
    args = parser.parse_args()
    data = build(args.xml)
    target = ROOT / SOURCE_PATH
    result = (json.dumps(data, indent=2, ensure_ascii=False) + "\n").encode()
    if args.write:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(result)
    elif target.read_bytes() != result:
        raise SystemExit("Saved AUCell role record differs from its verified reconstruction.")
    print(f'{data["checked_papers"]} papers, {data["matched_studies"]} AUCell methods, {data["named_paragraphs"]} body paragraphs, {sha(result)}')
