"""Re-screen the fixed 250 full texts for ARACNe, including references and expanded names."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs, words

PATTERN = re.compile(r"\bARACNe\b|\bARACNe[-–‐ ]AP\b|algorithm for (?:the )?reconstruction of accurate (?:cellular|regulatory) networks", re.I)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def screen(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    identities, candidates, ledger = [], {}, {}
    if len(papers) != 250:
        raise ValueError("Fixed paper count changed")
    for row in papers:
        raw = gzip.decompress((cache / (row["pmcid"]+".xml.gz")).read_bytes())
        digest, pid = sha(raw), row["paper_id"]
        if digest != row["xml_sha256"]:
            raise ValueError("Original full text changed: "+pid)
        identities.append([pid,digest])
        article = ElementTree.fromstring(raw)
        sections = paragraphs(article)
        if PATTERN.search(words(article)):
            candidates[pid] = [{"paragraph":p["paragraph_index"],"section":p["section"],
                                "sha256":sha(p["text"].encode())} for p in sections if PATTERN.search(p["match_text"])]
        matches = [item["evidence_paragraph_sha256"] for item in row["tools"] if item["tool_id"]=="aracne"]
        if matches:
            ledger[pid] = matches
    if list(candidates)!=["P134"] or list(ledger)!=["P134"] or len(ledger["P134"])!=1:
        raise ValueError("New candidate requires review")
    evidence = candidates["P134"]
    if ledger["P134"][0] not in [p["sha256"] for p in evidence]:
        raise ValueError("Missing ledger evidence")
    primary, = [p for p in evidence if p["sha256"]==ledger["P134"][0]]
    primary = dict(primary,index=primary["paragraph"])
    return {"papers":{"P134":{"primary":primary}}, "screened":len(papers), "pattern":PATTERN.pattern,"includes_reference_sections":True,
            "fixed_xml_set_sha256":sha(json.dumps(identities,separators=(",",":")).encode()),
            "full_text_candidates":list(candidates),"indexed_paragraphs":candidates,
            "ledger_sha256":ledger,"direct_use":["P134"], "pmcid":"PMC13553295","doi":"10.1038/s41588-026-02714-8",
            "reported_software_build":None, "roles":{"new_bulk":["CUMC","ICGC","UNC"],"reused_bulk":["TCGA"],
            "new_single_cell":"Elyada, 500 random malignant cells of 1,856 from 6 patients",
            "separate_single_nucleus":"A Hwang-specific ARACNe network was built for snRNA-seq",
            "bulk_parameters":{"bootstraps":100,"mi_pvalue":1e-8,"adjustment":"multiple hypotheses; exact bulk correction stage unspecified"},
            "scNET_parameters":{"bootstraps":100,"mi_pvalue":1e-8,"adjustment":"Bonferroni","expression":"log2CPM","sampled_cell_ids":None},
            "activity_step":"506 of 1,835 regulators had >50 scNET targets. Other activities used four bulk networks; prune regulons to 50 before metaVIPER."},
            "source_roles":{"paper_XML":"Main Results and Methods and ref. 30 identify the CUMC source.",
            "MOESM1_pp2_4":"Direct bulk inference, TCGA re-use, Elyada parameter details, and separate Hwang snRNA analysis.",
            "MOESM2_p1":"Reporting Summary confirms CUMC/ICGC/UNC direct and TCGA re-use.",
            "ref30":"Curiel-Garcia et al., bioRxiv 2025 revision, DOI 10.1101/2023.03.19.533333; explicitly identifies Figshare v2 for the CUMC-E interactome.",
            "method_refs":["10.1038/ng1532","10.1186/1471-2105-7-S1-S7","10.1093/bioinformatics/btw216"],
            "TCGA":"aracne.networks data 1.14.0; the package version does not identify the ARACNe-AP executable."}}


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    result=screen(args.xml_cache)
    with args.out.open("x") as out:
        json.dump(result,out,indent=2)
        out.write("\n")
