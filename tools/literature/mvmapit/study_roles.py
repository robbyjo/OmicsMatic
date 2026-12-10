"""Audit named mvMAPIT and standalone MAPIT against all 250 frozen XML objects."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

NAMED = re.compile(r"(?<![A-Za-z0-9])mvMAPIT(?![A-Za-z0-9])", re.I)
METHOD = re.compile(r"(?<![A-Za-z0-9])MAPIT(?![A-Za-z0-9])", re.I)
PRIMARY = "b42894e05664fc835a6584e0b8927006552bc24e1fe190b8269ef1b3a214c70a"
PAPER_ROLES = {
    3: "Introduction to the statistical method and the multi-trait extension.",
    4: "Introduction comparing model complexity and motivation.",
    30: "Names the R mvMAPIT package as the implementation for univariate MAPIT and states the default-settings policy.",
    31: "Single-core runtime comparison and memory limits.",
    32: "Describes measured small-sample and extrapolated biobank-scale runtime.",
    35: "Explicitly excludes MAPIT from the biobank null-calibration comparison and refers to earlier smaller-scale work. Table 1 lists SME and FAME.",
    42: "Presents baseline comparisons at SME-selected hematology loci and identifies the 10,000-person MAPIT subset.",
    43: "Interprets the blood-trait baseline results against genome-wide significance.",
    45: "Reports the selected-locus 10,000-person MAPIT baseline in the GWAS-mask analysis.",
}

def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    records=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    hashes={}
    mentions=[]
    raw_matches={}
    for paper in records:
        name=paper["paper_id"]
        raw=gzip.decompress((args.xml_cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        if digest(raw)!=paper["xml_sha256"]:
            raise ValueError("Frozen source mismatch for "+name)
        hashes[name]=digest(raw)
        tree=ET.fromstring(raw)
        full=" ".join(tree.itertext())
        if not (NAMED.search(full) or METHOD.search(full)):
            continue
        raw_matches[name]={"package":len(NAMED.findall(full)),"standalone_method":len(METHOD.findall(full))}
        for para in paragraphs(tree):
            text=para["text"]
            names=NAMED.findall(text)
            methods=METHOD.findall(text)
            if not (names or methods):
                continue
            idx=para["paragraph_index"]
            mentions.append(dict(paper=name,pmcid=paper["pmcid"],doi=paper["doi"],section=para["section"],
                                 paragraph=idx,paragraph_sha256=digest(text.encode()),xml_sha256=hashes[name],
                                 named_package_mentions=len(names),standalone_method_mentions=len(methods),
                                 role=PAPER_ROLES[idx] if name=="P242" else None))
    named=[m for m in mentions if m["named_package_mentions"]]
    if len(hashes)!=250 or set(raw_matches)!={"P242"} or {m["paragraph"] for m in mentions}!=set(PAPER_ROLES):
        raise ValueError("Manual resolution required for changed MAPIT article matches")
    primary,=(m for m in named if m["paragraph"]==30 and m["paragraph_sha256"]==PRIMARY)
    result=dict(status="PASS",frozen_papers=len(hashes),direct_uses=1,
                ordered_corpus_sha256=digest(json.dumps(hashes,sort_keys=True).encode()),
                xml_text_matches=raw_matches,mentions=mentions,papers={"P242":{"primary":primary}},
                reported_tool_version=None,reported_tool_command=None,
                paper_method="Single-trait marginal epistasis with the R package mvMAPIT. The full-cohort runtime was extrapolated. The real-trait MAPIT comparator tests used a random subset of 10,000 UK Biobank participants at selected loci.",
                count_boundary="The package and its univariate method account for one P242 software use. Mentions in background, captions, tables, headings, references and URLs supply no additional applied-paper credit.")
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open("x",encoding="utf8",newline="\n") as out:
        json.dump(result,out,indent=2,ensure_ascii=False)
        out.write("\n")

if __name__=="__main__":
    main()
