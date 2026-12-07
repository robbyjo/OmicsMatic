"""Verify all 250 original articles, source-page locators and published human HaploGrep assignments."""
import argparse
from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs
from supplementary_pdf_evidence import describe

DATA = ROOT/"docs/literature/omics-2023-2026/papers.json"
DIR = ROOT/"docs/literature/haplogrep2"
LOCATORS = {"P002": (33,"CR82"), "P045": (34,"CR70"), "P071": (21,"CR60"), "P180": (24,"bib63")}
SOFTWARE = re.compile(r"haplo[\s_\-]*grep|mitochondrial haplogroup classification in the era of high.throughput sequencing|"
                      r"an interactive haplogroup classification and analysis platform|"
                      r"10\.1002/humu\.21382|10\.1093/nar/(?:gkw233|gkad284)|10\.5281/zenodo\.7801633",re.I)
NEXT = {"P025": (36,37), "P041": (68,77), "P071": (32,33,36), "P180": (13,19)}
TABLES = {"P045":("Supplementary Data File 1",1,21), "P071":("S1.Sample info.",2,28), "P180":("WGS",2,13)}


def digest(raw):
    return sha256(raw).hexdigest()


def reference_table(pid, source_dir):
    from openpyxl import load_workbook
    name,header,column=TABLES[pid]
    book=load_workbook(source_dir/(pid+".xlsx"),read_only=True,data_only=True)
    try:
        values=list(book[name].values)
    finally:
        book.close()
    if values[header-1][0]!="Sample ID" or "haplogroup" not in values[header-1][column-1].lower():
        raise ValueError("Publisher workbook headers changed at "+pid)
    rows=[(i,row) for i,row in enumerate(values,1) if i>header and row[0] and row[column-1]]
    labels=[str(r[column-1]).strip() for _,r in rows]
    assigned=[v for v in labels if v!="–"]
    counts = dict(sheet=name,header_row=header,identifier_column=1,haplogroup_column=column,
                  first_row_with_haplogroup_field=rows[0][0],last_row_with_haplogroup_field=rows[-1][0],
                  nonblank_fields=len(labels),missing_en_dash=labels.count("–"),reported_assignments=len(assigned),
                  distinct_trimmed_reported_labels=len(set(assigned)))
    if pid=="P180":
        counts["assigned_by_source"]=dict(Counter(row[15] for _,row in rows))
    return counts


def audit(xml_cache, source_dir):
    cohort=json.loads(DATA.read_bytes())
    roles, identities, candidate = {},{},{}
    refs=json.loads((DIR/"STUDY-WORKBOOK-REFERENCES.json").read_bytes())["objects"]
    objects={r["paper_id"]:r for r in refs}
    for key in ("P041","P045","P071","P180","P045-reporting","P071-reporting"):
        r=objects[key]
        path=source_dir/(key+(".pdf" if key=="P041" or key.endswith("-reporting") else ".xlsx"))
        if digest(path.read_bytes())!=r["sha256"] or not r["full_generation_readback_verified"]:
            raise ValueError("Publisher supplementary source differs: "+key)
    for paper in cohort:
        pid,pmcid=paper["paper_id"],paper["pmcid"]
        raw=gzip.decompress((xml_cache/(pmcid+".xml.gz")).read_bytes())
        identities[pid]=digest(raw)
        if identities[pid]!=paper["xml_sha256"]:
            raise ValueError("Article source checksum differs: "+pid)
        x=ET.fromstring(raw)
        rows=paragraphs(x)
        meta=dict(pmcid=pmcid,doi=paper["doi"],xml_sha256=digest(raw))
        blocks=[loc for loc in ("front","body","back") if x.find(loc) is not None and
                SOFTWARE.search(" ".join("".join(x.find(loc).itertext()).split()))]
        citations=[r.get("id") for r in x.findall(".//ref-list/ref") if SOFTWARE.search("".join(r.itertext()))]
        if pid in LOCATORS:
            index,reference=LOCATORS[pid]
            row,=[q for q in rows if q["paragraph_index"]==index and SOFTWARE.search(q["text"])]
            if reference not in citations or "body" not in blocks: raise ValueError("Expected method citation missing at "+pid)
            record=dict(**meta,primary_index=index,section=row["section"] if pid!="P002" else "Methods (bibliographic citation)",
                        paragraph_sha256=digest(row["text"].encode()),reference_id=reference,source_kind="article-xml")
            if pid=="P002":
                record.update(role="bibliographic-method-attribution")
            else:
                version={"P045":"2.1.16","P071":"2","P180":"2"}[pid]
                record.update(role="human-mitochondrial-haplogroup-assignment",reported_version=version,
                              tree_build="17" if pid in {"P045","P071"} else None,table=reference_table(pid,source_dir))
                if pid in {"P045","P071"}:
                    r=objects[pid+"-reporting"]
                    record.update(reporting_summary=dict(source_url=r["source_url"],sha256=r["sha256"],generation=r["generation"],
                        physical_page=1 if pid=="P045" else 2, evidence_kind="visually-reviewed-original-image",section="Data analysis",
                        reported_version=version,tree_release_date="2016-02-18" if pid=="P045" else None))
            roles[pid]=record
        elif blocks or citations:
            raise ValueError("Review additional main article software evidence at "+pid)
        if pid=="P041":
            ref=objects[pid]
            pdf=describe(source_dir/"P041.pdf",ref["source_url"],1,25,"HaploGrep2")
            from pypdf import PdfReader
            text=PdfReader(source_dir/"P041.pdf",strict=True).pages[24].extract_text()
            if not re.search(r"mitochondrial lineages were assigned\s+using HaploGrep2",text,re.I):
                raise ValueError("Supplementary assignment attribution changed")
            roles[pid]=dict(**meta,source_kind="supplementary-pdf",role="human-mitochondrial-haplogroup-assignment",
                            reported_version="2",tree_build=None,section="Supplementary Note 7, physical PDF page 25 (printed page 24)",
                            evidence_pdf=pdf,reference_uri=ref["uri"],generation=ref["generation"],
                            source_access="NCI TE53 under the NCIG Governance Framework",
                            authors_data_statement="https://pmc.ncbi.nlm.nih.gov/articles/PMC10733150/#notes1")
        if pid in NEXT:
            marks=[]
            for i in NEXT[pid]:
                row,=[r for r in rows if r["paragraph_index"]==i]
                if "admixtools" not in row["text"].lower():raise ValueError("Next-review evidence differs at "+pid)
                marks.append(dict(paragraph_index=i,paragraph_sha256=digest(row["text"].encode())))
            candidate[pid]=dict(**meta,locators=marks)
    screen=json.loads((DIR/"SUPPLEMENT-SCREEN.json").read_bytes())
    additional={d["paper_id"] for d in screen["documents"] if d["matched_pages"] or any(p["matches"] for p in d["optical_pages"])}
    if len(cohort)!=250 or set(roles)!={"P002","P041","P045","P071","P180"} or additional!={"P041","P045","P071"}:
        raise ValueError("Reviewed corpus or human supplemental evidence changed")
    return dict(articles_checked=len(cohort), xml_corpus_sha256=digest(json.dumps(identities,sort_keys=True).encode()),
                scope="Full original bodies, front matter, figures, back matter and references, plus the 14 explicitly enumerated human-study PDFs.",
                reviewed_roles=roles, biological_studies=["P041","P045","P071","P180"], bibliography_only=["P002"],
                haplogrep3_reported_in_screened_sources=False,additional_crosswalk_source_outside_cohort="PMC9185412",
                next_candidate_admixtools_primary_anchors=candidate)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache",type=Path,required=True)
    cli.add_argument("--study-sources",type=Path,required=True)
    cli.add_argument("--write",action="store_true")
    args=cli.parse_args()
    out=(json.dumps(audit(args.xml_cache,args.study_sources),indent=2)+"\n").encode()
    dest=DIR/"SOURCE-ROLES.json"
    if args.write:dest.write_bytes(out)
    if dest.read_bytes()!=out:raise SystemExit("HaploGrep source evidence differs")
