"""Find all FitHiChIP mentions in the frozen corpus and distinguish method, figure and citation roles."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["papers","xml","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    corpus=json.loads(a.papers.read_bytes())
    sha=lambda b:hashlib.sha256(b).hexdigest()
    assert len(corpus)==250
    mentions=[]
    for paper in corpus:
        data=gzip.decompress((a.xml/(paper["pmcid"]+".xml.gz")).read_bytes())
        if b"fithichip" not in data.lower():continue
        root=ET.fromstring(data)
        body=[]
        for i,el in enumerate(root.iter("p")):
            text=" ".join("".join(el.itertext()).split())
            if "fithichip" in text.lower():body.append({"jats_p_all_elements_zero_based":i,"sha256":sha(text.encode())})
        references=sum("fithichip" in "".join(el.itertext()).lower() for el in root.iter("ref"))
        row=next(t for t in paper["tools"] if t["tool_id"]=="fithichip")
        primary,= [q for q in body if q["sha256"]==row["evidence_paragraph_sha256"]]
        roles={22:"Main Figure 4 legend embedded in Results paragraph",23:"Main Fig. 4c Nanog locus loop tracks",
               129:"Methods, calling Micro-C cis interactions between TF ChIP-seq peaks",
               158:"Extended Data Fig. 8i P2P loop display embedded in preceding paragraph",159:"Extended Data Fig. 8i P2P loop display"}
        for q in body:q["role"]=roles[q["jats_p_all_elements_zero_based"]]
        mentions.append({"paper":paper["paper_id"],"doi":paper["doi"],"pmcid":paper["pmcid"],"xml_sha256":sha(data),
                         "primary":dict(primary,catalog_paragraph_index=row["evidence_paragraph_index"],locator=row["evidence_locator"]),
                         "all_named_paragraphs_including_nested_captions":body,"bibliographic_citations":references})
    assert [q["paper"] for q in mentions]==["P013"]
    m=mentions[0]
    result={"frozen_papers":len(corpus),"papers_with_literal_mention":len(mentions),"direct_uses":1,
        "papers":{"P013":m},"source_host":"https://pmc.ncbi.nlm.nih.gov/articles/PMC11798873/",
        "historical_software_version":"Unspecified. A prepublication upstream commit with multiresolution Cooler support is available for a study-matched comparator.",
        "article_settings":{"COOL":"Nextflow-produced multiresolution contact matrix","PeakFile":"MACS2 broadPeak","BINSIZE":1000,"IntType":5,"LowDistThr":1000,"UppDistThr":2000000,"QVALUE":0.01,"UseP2PBackgrnd":0,"BiasType":1,"MergeInt":1},
        "genome":"Mouse MGSCv37/mm9","goals":"Identify significant Micro-C cis interactions connecting transcription-factor ChIP-seq peaks. Figure 4c shows Nanog and Extended Data Fig. 8i includes P2P loops."}
    a.out.parent.mkdir(parents=True,exist_ok=True)
    a.out.write_text(json.dumps(result,indent=2,ensure_ascii=False)+"\n",encoding="utf8")


if __name__=="__main__":main()
