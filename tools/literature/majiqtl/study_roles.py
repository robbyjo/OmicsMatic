"""Trace MAJIQTL independently of MAJIQ across all checksum-verified frozen XML articles."""
import argparse
import gzip
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs, words

def sha(data):
    return hashlib.sha256(data).hexdigest()

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("papers", "xml-dir", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    corpus = json.loads(args.papers.read_text(encoding="utf8"))
    named = re.compile(r"majiq[\s-]*tl",re.I)
    family = re.compile(r"majiq",re.I)
    direct, other, mentions = {}, [], {}
    for paper in corpus:
        raw = gzip.decompress((args.xml_dir / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert sha(raw) == paper["xml_sha256"]
        root = ET.fromstring(raw)
        whole = words(root)
        pid = paper["paper_id"]
        if family.search(whole) and not named.search(whole):
            other.append(pid)
        if not named.search(whole):
            continue
        records = [{"section": r["section"],"paragraph_index":r["paragraph_index"],
                    "sha256":sha(r["text"].encode()),"matched":sorted(set(named.findall(r["text"])))}
                   for r in paragraphs(root) if named.search(r["text"])]
        mentions[pid] = {"body_paragraphs":len(records),
                         "captions":sum(bool(named.search(words(e))) for e in root.findall(".//caption")),
                         "references":sum(bool(named.search(words(e))) for e in root.findall(".//ref"))}
        if not records:
            continue
        tool = next(t for t in paper["tools"] if t["tool_id"]=="majiqtl")
        match = next(r for r in records if r["sha256"]==tool["evidence_paragraph_sha256"])
        direct[pid] = {"doi":paper["doi"],"pmcid":paper["pmcid"],"xml_sha256":sha(raw),
                       "primary":match,"paragraphs":records,
                       "data_availability":next(r for r in records if r["section"]=="Data and code availability"),
                       "separate_algorithms":"MAJIQ supplies splice graph quantifications. MAJIQTL tests genotype associations, calibrates weighted gene-level error, and estimates splicing effect sizes."}
    assert len(corpus)==250 and sorted(direct)==["P190"]
    result={"frozen_papers":len(corpus),"direct_uses":len(direct),"papers":direct,
            "all_article_text_mentions":mentions,"separate_MAJIQ_text_only":sorted(other),
            "release_commit":"624e75ac6f8a7796b4891bca5e79ae95709314c0","paper_version_reported":None}
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8")

if __name__=="__main__":
    main()
