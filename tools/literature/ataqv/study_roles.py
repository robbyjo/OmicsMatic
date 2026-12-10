"""Audit ataqv in the complete archived 250-paper JATS corpus and distinguish the two P187 QC roles."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("papers","xml","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    records=json.loads(a.papers.read_bytes());assert len(records)==250
    papers={};mentions=[]
    groups={13:"Signac single-nucleus filtering with bulk liver peaks and EnsDb.Hsapiens.v86",
            16:"ataqv 1.0.0 pseudobulk read overlap and TSS enrichment",
            22:"Downstream FastQTL caQTL covariate selection including TSS enrichment"}
    for row in records:
        raw=gzip.decompress((a.xml/(row["pmcid"]+".xml.gz")).read_bytes())
        if b"ataqv" not in raw.lower():continue
        root=ET.fromstring(raw)
        paragraphs=[" ".join("".join(e.itertext()).split()) for e in root.iter("p")]
        ids=[i for i,t in enumerate(paragraphs) if "ataqv" in t.lower()]
        refs=sum("ataqv" in "".join(q.itertext()).lower() for q in root.iter("ref"))
        mentions.append({"paper":row["paper_id"],"named_JATS_paragraphs":ids,"references":refs})
        uses=[u for u in row["tools"] if u["tool_id"]=="ataqv"]
        if not uses:continue
        use,=uses; assert row["paper_id"]=="P187"
        data=[{"jats_p_zero_based":i,"sha256":hashlib.sha256(paragraphs[i].encode()).hexdigest(),"role":role} for i,role in groups.items()]
        primary,=[q for q in data if q["sha256"]==use["evidence_paragraph_sha256"]]
        papers[row["paper_id"]]={"pmcid":row["pmcid"],"doi":row["doi"],"primary":dict(primary,
            catalog_paragraph_index=use["evidence_paragraph_index"],locator=use["evidence_locator"]),
            "source_xml_sha256":hashlib.sha256(raw).hexdigest(),"related_method_roles":data,
            "reported_version":use["version_reported_near_name"],"organism":"Homo sapiens",
            "article_role":"QC of combined single-nucleus ATAC alignments for each donor and liver cell type. The paper names TSS enrichment and percentage of reads overlapping peaks."}
    assert set(papers)=={"P187"}
    out={"frozen_papers":len(records),"direct_uses":len(papers),"literal_mentions":mentions,"papers":papers,
         "analysis_inputs":{"filtered_BAM":"Paired, properly mapped, primary nuclear records, MAPQ >=30; unmapped, mate-unmapped, secondary, supplementary and duplicate records removed.",
                            "peaks":"MACS2 across donor-merged alignments by cell type, then ENCODE exclusion blacklist removal.",
                            "historical_unknowns":"The paper does not identify the precise pseudobulk ataqv TSS file, enrichment window, aggregation of read groups, invocation, or raw per-library ataqv JSON."}}
    a.out.parent.mkdir(exist_ok=True,parents=True);a.out.write_text(json.dumps(out,indent=2)+"\n",newline="\n")


if __name__=="__main__":main()
