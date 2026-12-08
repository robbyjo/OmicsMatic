"""Check the paper's published raw-data accessions and PMID crosslinks without participant searches."""
import argparse
import json
from pathlib import Path
import re
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

def audit(root):
    links={}
    for db in ["sra","gds","bioproject"]:
        query=urllib.parse.urlencode({"dbfrom":"pubmed","db":db,"id":"41468891","retmode":"xml"})
        url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/elink.fcgi?"+query
        try:
            with urllib.request.urlopen(url,timeout=15) as stream:tree=ET.parse(stream)
            if tree.find(".//ERROR") is not None:raise ValueError("Entrez link service error")
            links[db]=dict(status="checked",linked_records=len(tree.findall(".//LinkSetDb/Link/Id")),source=url)
        except (OSError,ValueError) as exc:links[db]=dict(status="not-resolved",error=type(exc).__name__)
    text=" ".join(ET.parse(root/"PMC12824617.1.xml").getroot().itertext())
    hits=re.findall(r"\b(?:GSE|SRP|PRJNA|EGAS|EGAD|ERP)\d+\b",text)
    return dict(doi="10.1016/j.ajhg.2025.12.004",pmid="41468891",published_raw_accessions=len(hits),article_links=links,
                scope="No original sample-level EM-seq files, full unfiltered DMRs, or per-sample matrix were obtained from the paper, cited workflow or supplemental Table S8. ClinVar submission concerns variants.")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);r=p.parse_args().root
    (r/"STUDY-ACCESS.json").write_text(json.dumps(audit(r),indent=2)+"\n")
