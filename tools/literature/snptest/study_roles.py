"""Re-screen the 250 hash-verified XMLs for the SNPTEST program."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import words, paragraphs


def audit(cache):
    identities=[]
    candidates={}
    primary=None
    pattern=re.compile(r"\bSNP[-_ ]?TEST\b",re.I)
    for row in json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes()):
        raw=gzip.decompress((cache/(row["pmcid"]+".xml.gz")).read_bytes())
        digest=hashlib.sha256(raw).hexdigest()
        if digest!=row["xml_sha256"]:
            raise ValueError("Corpus content changed for "+row["paper_id"])
        pid=row["paper_id"]
        identities.append([pid,digest])
        article=ElementTree.fromstring(raw)
        if pattern.search(words(article)):
            hits=[{"index":p["paragraph_index"],"section":p["section"],"sha256":hashlib.sha256(p["text"].encode()).hexdigest()}
                  for p in paragraphs(article) if pattern.search(p["match_text"])]
            candidates[pid]=hits
        for t in row["tools"]:
            if t["tool_id"]=="snptest":
                if pid!="P107" or primary is not None:
                    raise ValueError("Unexpected ledger attribution")
                primary,=[h for h in candidates[pid] if h["sha256"]==t["evidence_paragraph_sha256"]]
    if len(identities)!=250 or list(candidates)!=["P107"] or primary is None:
        raise ValueError("The fixed source census changed")
    return {"screened":250,"pattern":pattern.pattern,"includes_reference_sections":True,
            "xml_corpus_sha256":hashlib.sha256(json.dumps(identities,separators=(",",":")).encode()).hexdigest(),
            "full_text_candidates":candidates,"direct":["P107"],
            "papers":{"P107":{"primary":primary,"pmcid":"PMC13649558","doi":"10.1038/s41588-026-02713-9",
                              "version":"2.5.6","method":"additive genotype-probability logistic GWAS using newml",
                              "stratified":["EADI","Bonn","EADB-TOPMed except APOE2 strata"],
                              "carrier_interaction":["EADB-TOPMed"],"other_gwas_tools":["PLINK2","REGENIE"],
                              "cohort_table":"Supplementary Table 2 and its explanatory footnotes",
                              "code_release":"10.5281/zenodo.21358787"}}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    result=audit(a.xml_cache)
    a.out.parent.mkdir(parents=True,exist_ok=True)
    with a.out.open("x",encoding="utf-8",newline="\n") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
