"""Audit P029 SAINTq attribution separately from P032 SAINTexpress spectral-count scoring."""
import argparse
import gzip
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(ROOT/"tools/literature"))
from collect_omics_review import paragraphs

BASE="4b37006cd036dbfdc1c8c152e69283cd9449cbaf"
PATTERNS={
    "quantitative_name":r"(?<![A-Za-z0-9])SAINT[\s_-]*q(?:uant(?:itative)?)?(?![A-Za-z])",
    "method_reference_doi":r"10\.1002/pmic\.201500499",
    "method_reference_title":r"scoring protein[\s–-]+protein interactions in affinity purification",
    "expanded_family_name":r"significance analysis of (?:parallel |the )?interactome",
}
EXCERPTS=["quantifications of peptide fragments was used with Significance Analysis of INTeractome (SAINTq)",
          "filtered and formatted for SAINTq analysis"]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def snapshot(name):
    data=subprocess.check_output(["git","-C",str(ROOT),"show",BASE+":docs/literature/omics-2023-2026/"+name])
    return json.loads(data),sha(data)


def audit(cache):
    docs, pd=snapshot("papers.json")
    inventory, td=snapshot("tool-inventory.json")
    rows, verified={},{}
    for paper in docs:
        pid=paper["paper_id"];raw=gzip.decompress((cache/(paper["pmcid"]+".xml.gz")).read_bytes())
        assert paper["xml_sha256"]==sha(raw)
        verified[pid]=sha(raw)
        tree=ET.fromstring(raw)
        full=" ".join("".join(tree.itertext()).split())
        signals=[k for k,pat in PATTERNS.items() if re.search(pat,full,re.I)]
        if not signals:
            continue
        hits=[]
        for par in paragraphs(tree):
            m=[k for k,pat in PATTERNS.items() if re.search(pat,par["text"],re.I)]
            if m:
                hits.append(dict(section=par["section"],paragraph=par["paragraph_index"],sha256=sha(par["text"].encode()),
                                 matched_terms=m))
                if pid=="P029" and par["paragraph_index"]==55:
                    assert all(x in par["text"] for x in EXCERPTS)
        refs=[]
        for ref in tree.findall(".//ref"):
            text=" ".join("".join(ref.itertext()).split())
            m=[k for k,pat in PATTERNS.items() if re.search(pat,text,re.I)]
            if m:refs.append(dict(id=ref.get("id"),text_sha256=sha(text.encode()),matched_terms=m))
        rows[pid]=dict(pmcid=paper["pmcid"],doi=paper["doi"],xml_sha256=sha(raw),matched_terms=signals,body=hits,references=refs)
    assert len(verified)==250
    p=rows["P029"]
    assert p["body"][0]["sha256"]=="b0474843f6a2fae84d0ac82415507ce41a1fb6f71a1c4eb677a56985162148a2"
    assert any(r["id"]=="R80" for r in p["references"])
    specific={k for k,v in rows.items() if set(v["matched_terms"])-{"expanded_family_name"}}
    assert specific=={"P029"}
    current=next(p for p in docs if p["paper_id"]=="P029")
    diann=next(t for t in current["tools"] if t["tool_id"]=="diann")
    other=next(t for t in inventory if t["id"]=="saintexpress")
    assert diann["evidence_paragraph_sha256"]==p["body"][0]["sha256"]
    assert not any(t["id"].lower()=="saintq" or t["name"].lower()=="saintq" for t in inventory)
    return dict(status="PASS",frozen_papers=len(docs),search_patterns=PATTERNS,all_xml_hits=rows,
                primary=dict(paper_id="P029",pmcid=p["pmcid"],doi=p["doi"],xml_sha256=p["xml_sha256"],
                             section=p["body"][0]["section"],paragraph=55,sha256=p["body"][0]["sha256"],
                             matched_text="SAINTq",verbatim_excerpts=EXCERPTS,version_reported=None,
                             role="Scores interactions from DIA-NN peptide-fragment quantifications, comparing a control with a bait sample. The separately reported follow-on comparison uses maxLFQ intensities and corrected t tests.",
                             reported_selection="BFDR < 0.0025 (n=194 as reported); source attribution only."),
                reference=dict(locator="P029 reference 80",doi="10.1002/pmic.201500499",year=2016,
                               title="SAINTq: Scoring protein-protein interactions in affinity purification - mass spectrometry experiments with fragment or peptide intensity data.",
                               url="https://doi.org/10.1002/pmic.201500499"),
                distinct_source_uses=1,other_name_or_citation_only_papers=sorted(specific-{"P029"}),
                existing_at_revision=dict(commit=BASE,papers_json_sha256=pd,inventory_json_sha256=td,
                    saintexpress={"name":other["name"],"papers":other["papers"],"scope":"P032 spectral-count scoring."},
                    diann={"name":diann["tool"],"paper_id":"P029","paragraph":diann["evidence_paragraph_index"],
                           "sha256":diann["evidence_paragraph_sha256"],"scope":"Upstream fragment quantification."},
                    saintq_has_own_label=False,another_tool_represents_same_scoring=False),
                scope="No SAINTq runtime, numerical result or implementation credit is claimed by the P032 SAINTexpress work.")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    a=cli.parse_args()
    result=audit(a.xml_cache)
    with a.out.open("x",encoding="utf8",newline="\n") as f:
        json.dump(result,f,indent=2);f.write("\n")
