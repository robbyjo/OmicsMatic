"""Validate the frozen 250-paper cohort and locate six numerical or imaging software names."""
import argparse
import gzip
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs, list_item_paragraphs

PATTERNS = {key: re.compile(r"(?<![A-Za-z0-9_])(?:" + name + r")(?![A-Za-z_])", re.I)
            for key, name in {"numpy":"numpy", "scipy":"scipy", "scikit-learn":r"scikit[\s_\-‐‑–—]*learn|sklearn",
                              "statsmodels":"statsmodels", "semopy":"semopy", "diana":"diana"}.items()}


def scan(papers_file, xml_dir):
    papers = json.loads(papers_file.read_bytes())
    if len(papers) != 250 or len({paper["paper_id"] for paper in papers}) != 250:
        raise ValueError("Supply the complete 250-paper catalog")
    for paper in papers:
        raw = gzip.decompress((xml_dir/(paper["pmcid"]+".xml.gz")).read_bytes())
        if hashlib.sha256(raw).hexdigest() != paper["xml_sha256"]:
            raise ValueError("Frozen XML differs for " + paper["paper_id"])
        root = ET.fromstring(raw)
        for p in list(paragraphs(root)) + list(list_item_paragraphs(root)):
            for tool, pattern in PATTERNS.items():
                match = pattern.search(p["match_text"])
                if not match:
                    continue
                row = dict(paper_id=paper["paper_id"], pmcid=paper["pmcid"], doi=paper["doi"],
                           tool=tool, section=p["section"], xml_sha256=paper["xml_sha256"],
                           paragraph_sha256=hashlib.sha256(p["text"].encode()).hexdigest())
                for field in ("paragraph_index","anchor_kind","list_paragraph_ordinal","xml_id","xpath"):
                    if field in p:
                        row[field] = p[field]
                yield row, p["text"], p["match_text"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--papers",type=Path,required=True)
    parser.add_argument("--xml-dir",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args = parser.parse_args()
    observations = [row for row, _, _ in scan(args.papers, args.xml_dir)]
    with args.out.open("x", encoding="utf8") as dest:
        json.dump(observations, dest, indent=2, ensure_ascii=False)
        dest.write("\n")
