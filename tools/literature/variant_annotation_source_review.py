"""Verify ANNOVAR, REVEL and AlphaMissense study roles against the original 250 JATS articles."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import list_item_paragraphs, paragraphs, words

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "docs/literature/omics-2023-2026"
SOURCE = ROOT / "docs/literature/variant-annotation-studies/SOURCE-ROLES.json"
PATTERNS = {
    "annovar": re.compile(r"(?<![A-Za-z])w?ANNOVAR(?![A-Za-z])", re.I),
    "revel": re.compile(r"(?<![A-Za-z])(?:REVEL(?:_score)?|rare exome variant ensemble learner)(?![A-Za-z])", re.I),
    "alphamissense": re.compile(r"(?<![A-Za-z])Alpha[\s_-]*Missense(?![A-Za-z])", re.I),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(text):
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def primary_anchor(role):
    """Resolve either the catalog's paragraph number or a JATS list paragraph locator."""
    pointer = role["primary"]
    if "xml_id" in pointer:
        selected = [a for a in role["named_list_items"] if a.get("xml_id") == pointer["xml_id"]]
    else:
        selected = [a for a in role["named_paragraphs"] if a["paragraph_index"] == pointer["paragraph_index"]]
    require(len(selected) == 1, "Ambiguous or missing primary evidence")
    return selected[0]


def list_items(root):
    for row in list_item_paragraphs(root):
        anchor = {k: v for k, v in row.items() if k not in {"text", "match_text"}}
        yield row["match_text"], dict(anchor, paragraph_sha256=digest(row["text"]))


def census(papers, cache):
    contexts = {key: {} for key in PATTERNS}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        require(hashlib.sha256(raw).hexdigest() == paper["xml_sha256"], "Changed original XML: " + paper["pmcid"])
        root = ET.fromstring(raw)
        rows = paragraphs(root)
        nested = list(list_items(root))
        for tid, pattern in PATTERNS.items():
            named = []
            for row in rows:
                match = pattern.search(row["match_text"])
                if match:
                    named.append(dict(paragraph_index=row["paragraph_index"], section=row["section"],
                                      paragraph_sha256=digest(row["text"]), matched_text=match[0]))
            items = [dict(anchor, matched_text=m[0]) for text, anchor in nested if (m := pattern.search(text))]
            if named or items:
                contexts[tid][paper["paper_id"]] = dict(named_paragraphs=named, named_list_items=items)
    return contexts


def verify(cache, papers=None):
    if papers is None:
        papers = json.loads((DATA / "papers.json").read_text(encoding="utf-8"))
    verify_fixed_cohort(ROOT, DATA, papers)
    source = json.loads(SOURCE.read_text(encoding="utf-8"))
    require(len(papers) == source["checked_papers"] == 250, "Fixed cohort count differs")
    observed = census(papers, cache)
    paper_map = {p["paper_id"]: p for p in papers}
    require(set(source["roles"]) == set(PATTERNS), "Predictor list differs")
    for tid, by_paper in observed.items():
        roles = source["roles"][tid]
        require(roles.keys() == by_paper.keys(), "Named paper census differs for " + tid)
        for pid, evidence in by_paper.items():
            role = roles[pid]
            require(all(role[k] == paper_map[pid][k] for k in ("doi", "pmcid", "xml_sha256")),
                    "Paper identity differs: " + pid)
            require(all(role[k] == v for k, v in evidence.items()), "Named evidence differs: " + tid + " " + pid)
            require(role["review_disposition"] == "direct" and role["use_summary"] and role["scope"],
                    "Incomplete paper role: " + tid + " " + pid)
            primary_anchor(role)
    excluded = source["bibliographic_mentions"]
    require(len(excluded) == 1, "Unexpected bibliographic exclusions")
    context = excluded[0]
    require((context["paper_id"], context["tool_id"]) == ("P127", "alphamissense")
            and "P127" not in observed["alphamissense"], "P127 source disposition changed")
    p = paper_map["P127"]
    root = ET.fromstring(gzip.decompress((cache / (p["pmcid"] + ".xml.gz")).read_bytes()))
    ref = root.find(".//ref[@id='CR14']")
    require(ref is not None and PATTERNS["alphamissense"].search(words(ref)) and
            digest(words(ref)) == context["reference_sha256"], "P127 cited work differs")
    return {tid: len(rows) for tid, rows in observed.items()}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(verify(args.xml_cache), indent=2))
