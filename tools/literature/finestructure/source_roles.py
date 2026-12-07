"""Check the fixed primary articles and distinguish software application from a cited earlier analysis."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs
from admixtools2.source_roles import clean
from supplementary_pdf_evidence import describe

NAME=re.compile(r"\bfine[\s_-]*structure(?![a-z_])|paintmychromosomes|danjlawson/finestructure",re.I)
METHOD=re.compile(r"inference of population structure using dense haplotype data|10\.1371/journal\.pgen\.1002453",re.I)
PAINTER=re.compile(r"\bchromo(?:some)?[\s_-]*painter(?![a-z_])|\bchromo[\s_-]*combine\b",re.I)
APPLIED={"P041":(74,"CR33","4.0.1"),"P180":(17,"bib51","4.1.1")}
def digest(data):
    return sha256(data).hexdigest()

def audit(cache, supplement):
    paper_root=ROOT/"docs/literature"
    papers=json.loads((paper_root/"omics-2023-2026/papers.json").read_bytes())
    hashes={};hits={};roles={};other_apps={"chromopainter":{},"chromocombine":{}}
    for paper in papers:
        pid=paper["paper_id"];pmc=paper["pmcid"]
        raw=gzip.decompress((cache/(pmc+".xml.gz")).read_bytes())
        hashes[pid]=digest(raw)
        if hashes[pid]!=paper["xml_sha256"]:
            raise ValueError(f"Changed source article {pid}")
        doc=ET.fromstring(raw)
        refs=[el.get("id") for el in doc.findall(".//ref-list/ref") if METHOD.search(clean(el))]
        if pid=="P002":
            if refs:raise ValueError("Additional bibliography match requires review")
            continue
        checks=list(paragraphs(doc))
        direct=[r["paragraph_index"] for r in checks if NAME.search(r["text"])]
        context=[r["paragraph_index"] for r in checks if PAINTER.search(r["text"])]
        alias=any("finestructure" in value.lower() or "paintmychromosomes" in value.lower()
                  for el in doc.iter() if el.tag in ("ext-link","uri") for value in el.attrib.values())
        if not (direct or context or refs or alias):continue
        hits[pid]=dict(name_paragraphs=direct,painting_context_paragraphs=context,method_references=refs,repository_or_project_url=alias)
        if pid in APPLIED:
            index,cite,version=APPLIED[pid]
            par=next(r for r in checks if r["paragraph_index"]==index)
            if not any(NAME.search(clean(p)) and version in clean(p) for p in doc.findall(".//body//p")) or cite not in refs:
                raise ValueError(f"Unconfirmed version or citation in {pid}")
            # The publisher's immediately following superscript is a citation number.
            roles[pid]=dict(pmcid=pmc,doi=paper["doi"],xml_sha256=hashes[pid],paragraph_index=index,section=par["section"],
                            paragraph_sha256=digest(par["text"].encode()),citation=cite,matched_text="fineSTRUCTURE",reported_version=version)
        elif pid=="P175":
            par=next(q for q in checks if q["paragraph_index"]==39)
            if not (NAME.search(par["text"]) and "Lo et al." in par["text"]):raise ValueError("Earlier-study attribution changed")
        else:raise ValueError(f"Additional source role requires review: {pid}")
        if pid=="P180":
            row=next(r for r in checks if r["paragraph_index"]==16)
            if not re.search(r"CHROMOPAINTER version 2", row["text"]) or "ChromoCombine was applied" not in row["text"]:
                raise ValueError("Painter/combiner direct application changed")
            for tool,match,version in [("chromopainter","CHROMOPAINTER","2"),("chromocombine","ChromoCombine",None)]:
                other_apps[tool][pid]=dict(source_kind="article-xml",pmcid=pmc,doi=paper["doi"],xml_sha256=hashes[pid],
                    paragraph_index=16,paragraph_sha256=digest(row["text"].encode()),section=row["section"],
                    citation="bib51",matched_text=match,reported_version=version)
        if pid=="P041":
            ref=next(r for r in json.loads((paper_root/"finestructure/STUDY-REFERENCES.json").read_bytes())["previously_pinned_publisher_files"] if r["name"]=="P041-supp.pdf")
            if digest(supplement.read_bytes())!=ref["sha256"]:raise ValueError("Original supplement changed")
            for tool,match in [("chromopainter","CHROMOPAINTER"),("chromocombine","chromocombine")]:
                pdf=describe(supplement,ref["source_url"],1,12,match)
                from pypdf import PdfReader
                page=PdfReader(supplement,strict=True).pages[11].extract_text(extraction_mode="plain")
                if not re.search(r"CHROMOPAINTER\s+was\s+run\s+with\s+default\s+settings",page) or "chromocombine" not in page:
                    raise ValueError("Published software roles changed")
                other_apps[tool][pid]=dict(source_kind="supplementary-pdf",pmcid=pmc,doi=paper["doi"],xml_sha256=hashes[pid],reported_version=None,
                    evidence_pdf=pdf,reference_uri=ref["uri"],generation=ref["generation"],
                    section="Supplementary Note 4, physical PDF page 12 (printed page 11)",matched_text=match)
    if set(hits)!={"P041","P175","P180"} or set(roles)!=set(APPLIED) or len(hashes)!=250:
        raise ValueError("Fixed corpus or source scope differs")
    return dict(status="PASS",articles_checked=len(hashes),xml_corpus_sha256=digest(json.dumps(hashes,sort_keys=True).encode()),
                applied=roles,other_applied_programs=other_apps,hits=hits,other_roles={"P175":"Attributes fineSTRUCTURE to Lo et al.'s earlier Taiwanese analysis."},
                independent_figures={"P041":["Fig. 2f","Extended Data Fig. 4","Supplementary Note 4, physical page 12", "Reporting Summary, physical page 1"],
                                     "P180":["Supplementary Figures S9 and S10, physical pages 10â€“11"]})

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--p041-supplement",type=Path,required=True)
    p.add_argument("--write",action="store_true")
    args=p.parse_args();report=audit(args.xml_cache,args.p041_supplement);data=(json.dumps(report,indent=2)+"\n").encode()
    out=ROOT/"docs/literature/finestructure/SOURCE-ROLES.json"
    if args.write:
        out.parent.mkdir(parents=True,exist_ok=True);out.write_bytes(data)
    if out.read_bytes()!=data:raise SystemExit("Source-role audit changed")
