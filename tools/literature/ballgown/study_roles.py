"""Audit the frozen full-text corpus and the software assignments for P223."""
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

def digest(data):
    return hashlib.sha256(data).hexdigest()

def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    args=cli.parse_args()
    hashes={};mentions={}
    rg=re.compile(r"\bBallgown\b",re.I)
    records=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    for paper in records:
        pid=paper["paper_id"]
        raw=gzip.decompress((args.xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        hashes[pid]=digest(raw)
        assert hashes[pid]==paper["xml_sha256"]
        tree=ET.fromstring(raw)
        if not rg.search(" ".join(tree.itertext())):
            continue
        matches=[dict(section=p["section"],paragraph=p["paragraph_index"],sha256=digest(p["text"].encode()),
                      matched=rg.findall(p["text"])) for p in paragraphs(tree) if rg.search(p["text"])]
        mentions[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=hashes[pid],primary=matches[0] if matches else None,
                           body_matches=matches)
    assert len(hashes)==250 and set(mentions)=={"P102","P223"} and len(mentions["P223"]["body_matches"])==1
    assert mentions["P102"]["primary"] is None
    ref=mentions.pop("P102")
    ref.update(locator="Reference CR73",scope="Pertea et al. protocol title only; no reported Ballgown use.")
    primary=mentions["P223"]["primary"]
    assert primary["paragraph"]==10 and primary["sha256"]=="4c5b5a51658efb96cabd0943ccfec2ce8e97b73de281161bc3befafcfa197df1"
    data=dict(status="PASS",frozen_papers=len(hashes),direct_uses=1,papers=mentions,citation_only={"P102":ref},ordered_corpus_sha256=digest(json.dumps(hashes,sort_keys=True).encode()),
              role="P223 lists Ballgown with HISAT2 and StringTie in GRCh38 short-read processing. No edition, Ballgown function, options, input ctab, or result uniquely attributed to Ballgown is specified.",
              other_roles=dict(Salmon="Generates read counts",edgeR="Differential gene expression",reference_54="Kim et al., HISAT2 and HISAT-genotype, DOI 10.1038/s41587-019-0201-4"),
              access=dict(public_series="GSE272900",other_rna_sequencing="Available upon request, subject to participant consent; not requested."))
    with args.out.open("x",encoding="utf8",newline="\n") as f:
        json.dump(data,f,indent=2);f.write("\n")

if __name__=="__main__":
    main()
