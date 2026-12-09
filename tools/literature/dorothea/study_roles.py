"""Screen the fixed review corpus for DoRothEA and recover the previously read P169 figure edges."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import runpy
import sys
from xml.etree import ElementTree

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs, words


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def screen(cache):
    cohort=json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    matches={}
    identities=[]
    ledger={}
    availability=[]
    name_only={}
    pattern=re.compile(r"\bDoRothEA\b",re.I)
    for row in cohort:
        pid=row["paper_id"]
        raw=gzip.decompress((cache/(row["pmcid"]+".xml.gz")).read_bytes())
        digest=sha(raw)
        if digest!=row["xml_sha256"]:
            raise ValueError("Unexpected fixed article bytes for "+pid)
        identities.append([pid,digest])
        tree=ElementTree.fromstring(raw)
        # A reference number immediately following a name can hide a word boundary.
        if "dorothea" in "".join(tree.itertext()).casefold():
            matches[pid]=[{"index":p["paragraph_index"],"section":p["section"],"sha256":sha(p["text"].encode())}
                          for p in paragraphs(tree) if pattern.search(p["match_text"])]
            if pid == "P025":
                author_names = [words(n) for n in tree.findall(".//contrib/name/given-names") if words(n).casefold() == "dorothea"]
                if len(author_names) != 1 or matches[pid]:
                    raise ValueError("Unexpected P025 context")
                name_only[pid] = "Author given name, Dorothea Mylopotamitaki."
            elif pid == "P169":
                availability = [sha(words(p).encode()) for p in tree.findall(".//notes[@notes-type='data-availability']/p") if pattern.search(words(p))]
        for record in row["tools"]:
            if record["tool_id"]=="dorothea":
                matched, = [p for p in matches[pid] if p["sha256"] == record["evidence_paragraph_sha256"]]
                ledger[pid] = matched
    if len(cohort)!=250 or set(ledger)!={"P169"} or set(matches)!=set(ledger) | set(name_only) or len(availability)!=1:
        raise ValueError("Additional ledger evidence requires review")
    return {"screened":len(cohort),"full_xml_search":"case-insensitive substring: dorothea","methods_paragraph_pattern":pattern.pattern,"includes_reference_sections":True,
            "xml_corpus_sha256":sha(json.dumps(identities,separators=(",",":")).encode()),
            "full_text_candidates":matches,"excluded_name_matches":name_only,"direct":["P169"],
            "papers":{"P169":{"primary":ledger["P169"],"doi":"10.1038/s41588-024-01900-w","pmcid":"PMC11525171",
            "role":"Existing human transcription-factor–target annotation from DoRothEA and OmniPath within oncoEnrichR.",
            "paper_named_wrapper":"oncoEnrichR 1.4.2.1","software_engine":"oncoEnrichR 1.4.2",
            "data_availability_paragraph_sha256":availability[0],
            "paper_named_DoRothEA_version":None,"paper_named_confidence_cutoff":None,
            "verified_wrapper_default_minimum_confidence":"D","TF_activity_estimation_reported":False,
            "distinct_motif_enrichment":"JASPAR 2022 and accessible chromatin; separate from DoRothEA annotation."}}}


def figure_edges(out):
    module=runpy.run_path(str(ROOT/"tools/literature/omnipath/p169_study.py"))
    chosen=module["FIG7_EDGES"]
    if len(chosen["pancancer"])!=15 or len(chosen["global"])!=14:
        raise ValueError("Readback set changed")
    with out.open("x",encoding="utf-8",newline="") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(["collection","tf","target","displayed_mode"])
        for group,rows in chosen.items():
            for reg,gene,mode in rows:
                w.writerow([group,reg,gene,mode])


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="op",required=True)
    s=sub.add_parser("screen");s.add_argument("--xml-cache",type=Path,required=True);s.add_argument("--out",type=Path,required=True)
    e=sub.add_parser("figure-edges");e.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    a.out.parent.mkdir(parents=True,exist_ok=True)
    if a.op=="screen":
        j=screen(a.xml_cache)
        with a.out.open("x",encoding="utf-8",newline="\n") as f:
            json.dump(j,f,indent=2);f.write("\n")
    else:
        figure_edges(a.out)
