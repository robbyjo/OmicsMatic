"""Identify Peakachu use in all frozen articles and verify P003 method anchors."""
import argparse
import gzip
import hashlib
import json
import re
import xml.etree.ElementTree as ET
from pathlib import Path

LABEL = re.compile(r"\bPeakachu\b",re.IGNORECASE)
METHODS = [
    ("Cross-platform evaluation","hybrid approach",["platform-specific","SPRITE","GAM"]),
    ("Hi-C and Micro-C","For Hi-C and Micro-C",["GM12878","2-kb, 5-kb and 10-kb","manually adjusted"]),
    ("ChIA-PET","For ChIA-PET",["23 Peakachu models","other 22 chromosomes","90%","2-kb and 5-kb"]),
    ("PLAC-seq","For PLAC-seq",["MAPS","5-kb","ChIA-PET"]),
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("papers","xml","out"):
        parser.add_argument("--"+name,type=Path,required=True)
    args = parser.parse_args()
    papers = json.loads(args.papers.read_bytes())
    if len(papers) != 250 or len({p["doi"] for p in papers}) != 250:
        raise ValueError("Expected the frozen 250-paper cohort")
    hits = []
    for paper in papers:
        xml = gzip.decompress((args.xml/(paper["pmcid"]+".xml.gz")).read_bytes())
        if hashlib.sha256(xml).hexdigest() != paper["xml_sha256"]:
            raise ValueError("Frozen source digest changed for "+paper["paper_id"])
        root = ET.fromstring(xml)
        count = len(LABEL.findall(" ".join(root.itertext())))
        if not count:
            continue
        observations = [u for u in paper["tools"] if u["tool_id"] == "peakachu"]
        if paper["paper_id"] != "P003" or len(observations) != 1:
            raise ValueError("Review unexpected Peakachu occurrence in "+paper["paper_id"])
        paragraphs = [" ".join("".join(p.itertext()).split()) for p in root.findall(".//body//p")]
        anchors = []
        for label, phrase, required in METHODS:
            matches = [p for p in paragraphs if "peakachu" in p.lower() and phrase in p and all(t in p for t in required)]
            if len(matches) != 1:
                raise ValueError("Review source-method anchor for "+label)
            anchors.append({"method":label,"paragraph_sha256":hashlib.sha256(matches[0].encode()).hexdigest()})
        hits.append({"paper":paper["paper_id"],"doi":paper["doi"],"pmcid":paper["pmcid"],
                     "source_disposition":"named_operation","xml_occurrences":count,
                     "catalog_evidence_sha256":observations[0]["evidence_paragraph_sha256"],
                     "source_url":paper["fulltext_url"],"role":observations[0]["use_summary"],
                     "xml_sha256":paper["xml_sha256"],"methods":anchors})
    if [p["paper"] for p in hits] != ["P003"]:
        raise ValueError("Review the corpus before assigning Peakachu credit")
    result = {"fixed_papers":len(papers),"papers_with_a_mention":len(hits),"direct_uses":1,"rows":hits}
    with args.out.open("x",encoding="utf-8") as stream:
        json.dump(result,stream,indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
