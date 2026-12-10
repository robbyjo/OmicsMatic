"""Verify MosCoverY attribution over the 250 immutable primary articles and identify published supplementary comparisons."""
import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

BASE=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(BASE/"tools/literature"))
from collect_omics_review import paragraphs,words


def audit(cache):
    papers=json.loads((BASE/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    corpus={}; hits={}; pattern=re.compile(r"\bMosCoverY\b",re.I)
    for p in papers:
        raw=gzip.decompress((cache/(p["pmcid"]+".xml.gz")).read_bytes())
        digest=hashlib.sha256(raw).hexdigest()
        assert digest==p["xml_sha256"]
        corpus[p["paper_id"]]=digest
        doc=ET.fromstring(raw)
        if not pattern.search(" ".join(doc.itertext())):continue
        uses=[x for x in p["tools"] if x["tool_id"]=="moscovery"]
        assert p["paper_id"]=="P216" and len(uses)==1
        records={}; mentions=[]
        for row in paragraphs(doc):
            if not (pattern.search(row["text"]) or row["paragraph_index"] in (11,12,13,14,15,16,17,18,29,30)):
                continue
            info=dict(section=row["section"],paragraph=row["paragraph_index"],sha256=hashlib.sha256(row["text"].encode()).hexdigest())
            records[row["paragraph_index"]]=info
            if pattern.search(row["text"]):mentions.append(info)
        primary=records[uses[0]["evidence_paragraph_index"]]
        assert primary["paragraph"]==31 and primary["section"]==uses[0]["evidence_section"]
        supp=[dict(id=n.get("id"),title=words(n.find("caption"))) for n in doc.findall(".//supplementary-material")]
        hits[p["paper_id"]]=dict(doi=p["doi"],pmcid=p["pmcid"],xml_sha256=digest,primary=primary,mentions=mentions,
          normalization=records[16],fraction_equation=records[18],genotype_analysis=records[29],conditional_association=records[30],code=records[65],
          published_binary_gwas=records[43],published_quantitative_gwas=records[44],supplements=supp)
    assert len(papers)==250 and list(hits)==["P216"]
    return dict(status="PASS",frozen_papers=len(papers),direct_uses=len(hits),papers=hits,
        corpus_sha256=hashlib.sha256(json.dumps(corpus,sort_keys=True).encode()).hexdigest(),
        software_git="9244f6760b0a3200ad45389a65798217a05a49dc",archive_doi="10.5281/zenodo.14205915",
        paper_version="Primary text links GitHub without a version. Archived v1 is an independently pinned author release.",
        role="Estimate mosaic loss of chromosome Y from matched Y-to-autosomal coverage and compare with complementary estimates. mosdepth provides exon medians, MatchIt selects controls, and REGENIE plus GCTA-COJO perform association testing.")
if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache",type=Path,required=True);cli.add_argument("--out",type=Path,required=True)
    a=cli.parse_args()
    with a.out.open("x",encoding="utf-8",newline="\n") as f:json.dump(audit(a.xml_cache),f,indent=2);f.write("\n")
