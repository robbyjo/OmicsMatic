"""Screen the entire frozen article corpus and bind P046's scDist methods and figure locators."""
import argparse,gzip,hashlib,json,re,sys
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

def sha(b):
    return hashlib.sha256(b).hexdigest()

def audit(cache):
    papers=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    rx=re.compile(r"(?<![A-Za-z])sc[\s-]*Dist(?![A-Za-z])",re.I)
    hits={};all_xml=[];digests={}
    for r in papers:
        pid=r["paper_id"];raw=gzip.decompress((cache/(r["pmcid"]+".xml.gz")).read_bytes())
        assert sha(raw)==r["xml_sha256"];digests[pid]=sha(raw)
        t=ET.fromstring(raw)
        if not rx.search(" ".join(t.itertext())):continue
        all_xml.append(pid)
        body=[dict(section=p["section"],paragraph=p["paragraph_index"],sha256=sha(p["text"].encode())) for p in paragraphs(t) if rx.search(p["text"])]
        figures=[]
        for f in t.findall(".//fig"):
            cap=f.find("caption")
            if cap is None:continue
            text=" ".join("".join(cap.itertext()).split())
            if rx.search(text):
                figures.append(dict(id=f.get("id"),label=f.findtext("label"),caption_sha256=sha(text.encode())))
        if body:
            hits[pid]=dict(doi=r["doi"],pmcid=r["pmcid"],xml_sha256=sha(raw),body=body,figures=figures,
                           primary=next(x for x in body if x["paragraph"]==48))
    assert len(papers)==250 and list(hits)==["P046"]
    assert hits["P046"]["primary"]["sha256"]=="00f756f3938c6e375d58bf4d3b45de3442e1cbe876f51f93af14040144ce8bb6"
    return dict(status="PASS",frozen_papers=250,direct_uses=1,papers=hits,full_xml_hits=all_xml,
                ordered_corpus_sha256=sha(json.dumps(digests,sort_keys=True).encode()),
                roles={"figure_3d":"Estimate a distance and interval for each cell class and comparison.",
                       "extended_data_5c":"The caption attributes a feature-importance scatterplot to scDist. On PDF page 20 the panel displays twelve expression UMAPs. The deposited scripts call distGenes on signed beta.hat. How those signed results determined the displayed UMAPs is unverified.",
                       "separate_methods":"SCTransform normalization; cell proportions and gene-level differential expression use separately attributed tools."},
                package_version="1.1.5",normalization_version="0.4.3")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--xml-cache",required=True,type=Path);cli.add_argument("--out",required=True,type=Path)
    a=cli.parse_args()
    with a.out.open("x",encoding="utf8",newline="\n") as f:json.dump(audit(a.xml_cache),f,indent=2);f.write("\n")
