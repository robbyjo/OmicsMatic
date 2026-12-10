"""Locate the source-reported MAGIC package version and use in the frozen literature."""
import argparse
import gzip
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

MATCH = re.compile(r"\bmagic(?:[- ]impute)?\b|recovering gene interactions from single.cell data using data diffusion|10\.1016/j\.cell\.2018\.05\.061", re.I)
VERSION = "fc94f72e4021ea383417332ae0708c3b1a9e051c304f71add3b322564f8d0502"
ROLE = "fdf34b81ceb66604bbc42478f2d06eb90c29805d1215bf9ec6862d0afe7f7af9"


def digest(data):
    return hashlib.sha256(data).hexdigest()


def audit(directory):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_text(encoding="utf-8"))
    assert len({p["doi"] for p in papers}) == len(papers) == 250
    hits = {}
    for paper in papers:
        raw = gzip.decompress((directory / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert digest(raw) == paper["xml_sha256"], paper["paper_id"]
        root = ET.fromstring(raw)
        content = " ".join("".join(root.itertext()).split())
        if not MATCH.search(content) and not MATCH.search(raw.decode()):
            continue
        pid = paper["paper_id"]
        rec = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=digest(raw))
        if pid == "P062":
            by_index = {p["paragraph_index"]: p for p in paragraphs(root)}
            records = []
            for index, key, phrase in [(41, VERSION, "magic-impute v.3.0.0"), (43, ROLE, "visualization of violin plots")]:
                par = by_index[index]
                assert digest(par["text"].encode()) == key and phrase in par["text"].lower()
                records.append(dict(paragraph=index, section=par["section"], sha256=key))
            rec.update(classification="reported package use", package="magic-impute", version="3.0.0",
                       role="P062 used magic-impute 3.0.0 to impute single-nucleus expression for violin plots.",
                       version_evidence=records[0], use_evidence=records[1])
        elif pid == "P055":
            ref, = [n for n in root.findall(".//ref-list/ref") if "recovering gene interactions from single-cell data" in "".join(n.itertext()).lower()]
            par, = [n for n in root.iter("p") if n.find(".//xref[@rid='" + ref.get("id") + "']") is not None]
            text = " ".join("".join(par.itertext()).split())
            assert "random walk" in text.lower() and "pseudocell" in text.lower().replace("-", "")
            rec.update(classification="method citation only", reference=ref.get("id"), citing_paragraph_sha256=digest(text.encode()),
                       role="The article cites the method when discussing random walks and pseudocell assignment.",
                       code_review="https://github.com/MacoskoLab/brain-atlas/tree/c478f73b5dc6e222275c4671e232f9ae1a6abab0")
        elif pid == "P150":
            url = "https://magicinvestigators.org/downloads/"
            assert any(url == n.get("{http://www.w3.org/1999/xlink}href") for n in root.iter("ext-link"))
            rec.update(classification="glycemic trait consortium", resource=url)
        else:
            raise ValueError("Review additional MAGIC match in " + pid)
        hits[pid] = rec
    assert list(hits) == ["P055", "P062", "P150"]
    return dict(status="PASS", papers_scanned=len(papers), matched_articles=hits, confirmed_package_uses=["P062"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("xml_directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = audit(args.xml_directory)
    with args.output.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(result, out, indent=2)
        out.write("\n")
