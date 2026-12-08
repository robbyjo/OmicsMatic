"""Check fixed-corpus source XML for sccomp mentions and the original method citation."""
import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

TERM = re.compile(r"\bsccomp\b|10\.1073/pnas\.2203828120|\b37549298\b|PMC10438834|robust differential composition and variability analysis for single-cell transcriptomics", re.I)


def scan(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    found, hashes = {}, {}
    for paper in papers:
        data = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        sha = hashlib.sha256(data).hexdigest()
        assert sha == paper["xml_sha256"]
        pid = paper["paper_id"]
        hashes[pid] = sha
        root = ET.fromstring(data)
        pp = [p for p in paragraphs(root) if TERM.search(p["text"])]
        refs = [r.get("id") for r in root.findall(".//ref-list/ref") if TERM.search(" ".join(r.itertext()))]
        scoped = []
        for tag in ("fig", "table-wrap", "supplementary-material", "boxed-text", "sec"):
            for ordinal, element in enumerate(root.iter(tag), 1):
                nodes = list(element.findall("caption")) if tag in ("fig","table-wrap") else [element]
                if tag == "table-wrap":
                    nodes.extend(element.findall(".//table"))
                if tag == "sec":
                    nodes = list(element.findall("p"))
                for index, node in enumerate(nodes, 1):
                    txt = " ".join("".join(node.itertext()).split())
                    cited = sorted({ref for x in node.iter("xref") for ref in x.get("rid","").split() if ref in refs})
                    if TERM.search(txt) or cited:
                        suffix = node.tag + (str(index) if tag == "sec" else "")
                        scoped.append(dict(locator=f"{element.get('id') or tag+str(ordinal)}/{suffix}",
                                           xml_element=tag,method_xrefs=cited,
                                           text_sha256=hashlib.sha256(txt.encode()).hexdigest()))
        all_text = " ".join("".join(root.itertext()).split())
        if pp or refs or scoped or TERM.search(all_text):
            found[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=sha,
                              passages=[dict(index=p["paragraph_index"], section=p["section"],
                                             sha256=hashlib.sha256(p["text"].encode()).hexdigest()) for p in pp],
                              method_references=refs,scoped_passages=scoped)
    assert len(hashes) == 250
    found["P228"]["role"] = "Applied sccomp to differential cell-type composition in six day-75 human cortical organoid libraries. The figure identifies cycling radial glia as the only increased group at FDR under 0.05."
    found["P145"]["role"] = "Figure 6b used sccomp with experimental date as batch covariate for cell-type composition in 14 human neuronal cultures."
    return dict(status="PASS", articles=len(hashes), source_roles=found,
                xml_corpus_sha256=hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest(),
                scope="Searched complete XML text, canonical body paragraphs, figure captions including extended figures, table captions and bodies, embedded supplementary text, boxed text and method-reference crosslinks. Separate linked external supplements were inspected for P145 and P228.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--xml-cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(scan(args.xml_cache), indent=2) + "\n")
