"""Verify the frozen 250-paper DeepRiPe source audit against the original full-text files."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs, words

NAME=re.compile(r"\bdeep[\s-]*ripe(?![a-z])",re.I)
METHOD_RE=re.compile(r"10\.1101/gr\.247494\.118|Deep neural networks for interpreting RNA.binding protein target preferences",re.I)


def audit(source):
    corpus=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    matches={}
    for paper in corpus:
        raw=gzip.decompress((source/(paper["pmcid"]+".xml.gz")).read_bytes())
        assert hashlib.sha256(raw).hexdigest()==paper["xml_sha256"]
        xml=ET.fromstring(raw)
        pars=paragraphs(xml)
        original={x["text"]:x for x in pars}
        refs=[r.get("id") for r in xml.findall(".//ref-list/ref") if
              NAME.search(" ".join(r.itertext())) or METHOD_RE.search("".join(r.itertext()))]
        body=[dict(paragraph_index=x["paragraph_index"],section=x["section"],paragraph_sha256=hashlib.sha256(x["text"].encode()).hexdigest())
              for x in pars if NAME.search(x["text"])]
        headings=[dict(paragraph_index=x["paragraph_index"],section=x["section"],paragraph_sha256=hashlib.sha256(x["text"].encode()).hexdigest(),text=x["text"])
                  for x in pars if NAME.search(x["section"]) and not NAME.search(x["text"])]
        linked=[]
        for x in xml.findall(".//body//p"):
            ids={v for a in x.iter("xref") for v in a.get("rid","").split()}.intersection(refs)
            if ids and words(x) in original:
                linked.append(dict(paragraph_index=original[words(x)]["paragraph_index"],references=sorted(ids)))
        if body or headings or refs:
            matches[paper["paper_id"]]=dict(doi=paper["doi"],pmcid=paper["pmcid"],xml_sha256=paper["xml_sha256"],
                                            body=body,named_method_sections=headings,method_references=refs,body_reference_links=linked)
    assert len(corpus)==250 and set(matches)=={"P154","P238"}
    assert [x["paragraph_index"] for x in matches["P154"]["body"]]==[11]
    assert [x["paragraph_index"] for x in matches["P154"]["named_method_sections"]]==[55]
    assert [x["paragraph_index"] for x in matches["P238"]["body"]]==[15,31]
    return dict(articles_checked=len(corpus),matches=matches,applied={
        "P154":{"version":None,"software_source":"ohlerlab/DeepRiPe (supplement reference accessed July 2022); modified sequence-only approach following Monti et al.",
            "role":"Signed ALT minus REF binding predictions for six RBPs in three cell lines. DeepRVAT used eight model-specific feature columns. The observed cohort feature importance is downstream of DeepRiPe.",
            "cohort_context":"161,822 unrelated UK Biobank participants of European ancestry; 12,704,497 exome variants annotated with 34 total features. The released quickstart is randomly generated.",
            "sources":["https://doi.org/10.1038/s41588-024-01919-z","https://doi.org/10.5281/zenodo.12742874","https://doi.org/10.5281/zenodo.12742896"]},
        "P238":{"version":None,"software_source":"Ghanbari and Ohler, Genome Research 2020; SpliTWAS code does not release the original DeepRiPe preprocessing script.",
            "role":"Empirical distributions of absolute allele-score differences for cis-SNPs within 500 bases of either associated exon splice site, with two schizophrenia-related human cohorts and matched control comparisons.",
            "data":"Table S3 supplies both per-allele model predictions for the query variants and p values for reported significant RBPs. The matched control draw identities and individual control scores are unavailable.",
            "sources":["https://doi.org/10.1016/j.ajhg.2024.06.001","https://github.com/gxiaolab/SpliTWAS/tree/adad2eaf647af97056e3043dce43ae2d82cfe956"]}})


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--xml-cache",type=Path,required=True)
    ap.add_argument("--write",action="store_true")
    args=ap.parse_args()
    destination=ROOT/"docs/literature/deepripe/PAPERS-SOURCE-ROLES.json"
    content=(json.dumps(audit(args.xml_cache),indent=2)+"\n").encode()
    if args.write:
        destination.parent.mkdir(parents=True,exist_ok=True)
        destination.write_bytes(content)
    assert destination.read_bytes()==content
