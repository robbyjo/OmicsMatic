"""Verify one frozen dupRadar paper use, its method citation and the stated QC attribution."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET
ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs
NAME=re.compile("dup[ -]?radar|10[.]1186/s12859-016-1276-2",re.I)
def sha(b):return hashlib.sha256(b).hexdigest()
def audit(cache):
    observed={}
    digests={}
    for article in json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes()):
        pid=article["paper_id"]
        raw=gzip.decompress((cache/(article["pmcid"]+".xml.gz")).read_bytes())
        digests[pid]=sha(raw)
        assert digests[pid]==article["xml_sha256"]
        x=ET.fromstring(raw)
        if not NAME.search(" ".join("".join(x.itertext()).split())):continue
        ps=[p for p in paragraphs(x) if NAME.search(p["text"])]
        refs=[r.get("id") for r in x.findall(".//ref-list/ref") if NAME.search("".join(r.itertext()))]
        assert pid=="P182" and len(ps)==1 and refs==["bib39"]
        p=ps[0]
        assert "Picard Tools" in p["text"] and "marked optical duplicates" in p["text"].lower()
        citation="".join(next(r for r in x.findall(".//ref-list/ref") if r.get("id")=="bib39").itertext())
        observed[pid]=dict(doi=article["doi"],pmcid=article["pmcid"],xml_sha256=digests[pid],version=None,
            primary=dict(section=p["section"],paragraph_index=p["paragraph_index"],matched_text="dupRadar",sha256=sha(p["text"].encode())),
            method_citation=dict(reference="bib39",doi=re.search(r"10[.]1186/s12859-016-\d+-[\dx]",citation).group()),
            role="The authors jointly name Picard and dupRadar in the optical-duplicate marking step. The upstream analyzeDuprates function quantifies existing duplicate flags by expression; a distinct markDuplicates wrapper delegates marking to Picard or bamUtil. P182 does not specify its exact function, commands, release, fit or threshold.",
            contemporaneous_pipeline={"STAR":"2.7.9a","Subread":"2.0.3","RSeQC":"4.0.0","reference":"GRCh38, Ensembl release 105"},
            original_EGA_data_first_three_batches=["EGAD00001005215","EGAD00001003355","EGAD00001001331"])
    assert len(digests)==250 and set(observed)=={"P182"}
    return dict(status="PASS",frozen_papers=250,direct_uses=1,papers=observed,
       xml_corpus_sha256=sha(json.dumps(digests,sort_keys=True).encode()),
       scope="Digest-verified XML corpus, including canonical paragraphs, captions, tables and reference lists. Public supplements and manuscript code are covered in STUDY-PUBLICATION.json.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--xml-cache",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();a.out.parent.mkdir(parents=True,exist_ok=True);a.out.write_text(json.dumps(audit(a.xml_cache),indent=2)+"\n",encoding="utf-8",newline="\n")
