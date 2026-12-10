"""Find all contextual uses of the APEX eQTL software in the fixed 250-article corpus."""
import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path
from xml.etree import ElementTree

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs, words

PATTERN=re.compile(r"(?<![A-Za-z])apex(?:2r)?(?![A-Za-z])",re.I)
OTHER={"P003":"Geometry of a topological domain triangle.","P050":"Anatomical orientation.",
       "P223":"Position in a transcription-factor hierarchy.","P233":"Apex BOND adhesive microscope slides."}


def sha(b):
    return hashlib.sha256(b).hexdigest()


def screen(cache):
    cohort=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    ordered=[]
    hits={}
    for row in cohort:
        pid=row["paper_id"]
        raw=gzip.decompress((cache/(row["pmcid"]+".xml.gz")).read_bytes())
        if sha(raw)!=row["xml_sha256"]:raise ValueError("XML digest mismatch "+pid)
        ordered.append([pid,sha(raw)])
        tree=ElementTree.fromstring(raw)
        text=" ".join(tree.itertext())
        if not PATTERN.search(text):continue
        matched=[{"index":p["paragraph_index"],"section":p["section"],"sha256":sha(p["text"].encode())}
                 for p in paragraphs(tree) if PATTERN.search(p["match_text"])]
        hits[pid]={"full_xml_mentions":len(PATTERN.findall(text)),"paragraphs":matched}
        if pid=="P212":
            entry,=[t for t in row["tools"] if t["tool_id"]=="apex"]
            primary,=[p for p in matched if p["sha256"]==entry["evidence_paragraph_sha256"]]
            partner,=[p for p in matched if p["index"]==15]
            paper={"primary":primary,"apex2r":{"primary":partner,"role":"All-but-one conditional summary statistics for each selected signal of a multisignal gene.","source":"https://github.com/lin-lab/apex/tree/master/src/R","paper_version":None,"helper_model_reported":False},"doi":row["doi"],"pmcid":row["pmcid"],
                "roles":["Single-cohort cis-eQTL scans and PEER-factor selection.",
                         "Fixed-effect meta-analysis using study score/variance-covariance information.",
                         "Stepwise conditional signal identification in the meta-analysis and separate cohorts.",
                         "Apex2R all-but-one conditioning for each signal in genes with two or more signals."],
                "subjects":{"FUSION":296,"GTEx_v8":706},"chosen_PEER_factors":{"FUSION":20,"GTEx_v8":40},
                "selection_threshold":0.00001,"reported_apex_version":None,"release_arguments_reported":False,
                "study_output_archive":"https://doi.org/10.5281/zenodo.16647432"}
    if len(ordered)!=250 or set(hits)!=set(OTHER)|{"P212"}:raise ValueError("Reinspect APEX contexts")
    return {"screened":250,"full_xml_pattern":PATTERN.pattern,"includes_reference_sections":True,
        "xml_corpus_sha256":sha(json.dumps(ordered,separators=(",",":")).encode()),
        "candidates":hits,"excluded":OTHER,"direct":["P212"],"papers":{"P212":paper}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("xml_cache",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open("x",encoding="utf-8",newline="\n") as f:
        json.dump(screen(a.xml_cache),f,indent=2)
        f.write("\n")
