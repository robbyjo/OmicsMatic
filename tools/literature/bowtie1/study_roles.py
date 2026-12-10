"""Resolve Bowtie 1 use against release numbers, canonical paragraphs and the original-method citation in every frozen article."""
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

FAMILY = re.compile("bowtie", re.I)
METHOD = re.compile(r"10\.1186/gb-2009-10-3-r25|ultrafast and memory-efficient alignment", re.I)
V2 = re.compile(r"bowtie\s*[-– ]?(?:\(?v(?:ersion)?[ .]*)?2|bowtie-bio", re.I)
ROLES = {
    "P001": (37, "1.3.1", "Removed rRNA reads from worm ribosome profiling, then aligned the retained reads to the longest coding transcript for each gene with 21-nt flanks."),
    "P124": (55, "1.0.0", "Aligned trimmed reads to human hg38 with a two-mismatch limit, best stratum and unique-placement suppression before blacklist filtering.")
}

def sha(data):
    return hashlib.sha256(data).hexdigest()

def scan(cache):
    catalog = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    hashes, found, other, excluded = {}, {}, {}, {}
    for item in catalog:
        pid = item["paper_id"]
        xml = gzip.decompress((cache / (item["pmcid"] + ".xml.gz")).read_bytes())
        hashes[pid] = sha(xml)
        assert hashes[pid] == item["xml_sha256"]
        tree = ET.fromstring(xml)
        cited = [r.get("id") for r in tree.findall(".//ref-list/ref") if METHOD.search("".join(r.itertext()))]
        canonical = list(paragraphs(tree))
        named = [p for p in canonical if FAMILY.search(p["text"])]
        if named:
            other[pid] = [p["paragraph_index"] for p in named]
        # Inspect captions, table cells, footnotes and supplement legends outside canonical Methods paragraphs.
        atypical = []
        for tag in ("p", "caption", "td", "fn", "supplementary-material"):
            for elem in tree.findall(".//" + tag):
                t = " ".join("".join(elem.itertext()).split())
                if any(not V2.match(t, m.start()) for m in FAMILY.finditer(t)):
                    atypical.append(sha(t.encode()))
        if pid in ROLES:
            pos, version, role = ROLES[pid]
            p = next(p for p in named if p["paragraph_index"] == pos)
            hit = re.search(r"Bowtie(?: v\.1\.3\.1|76 \(v1\.0\.0\))",p["text"])
            assert hit and cited and version in p["text"]
            found[pid] = dict(doi=item["doi"], pmcid=item["pmcid"], xml_sha256=hashes[pid],
                              version=version, role=role, method_references=cited,
                              primary=dict(section=p["section"], paragraph_index=pos, matched_text=hit.group(),
                                           sha256=sha(p["text"].encode())), other_named_paragraphs=[
                                               q["paragraph_index"] for q in named if q["paragraph_index"]!=pos])
        elif cited or atypical:
            excluded[pid] = dict(v1_method_references=cited, other_unresolved_text_sha256=sorted(set(atypical)))
    assert len(hashes) == 250 and set(found)==set(ROLES)
    assert set(excluded) == {"P102"}
    excluded["P102"]["decision"] = "Methods paragraph 46 explicitly reports v2.3.2 despite citing the original Bowtie publication."
    return dict(status="PASS",frozen_papers=len(hashes),direct_uses=len(found),papers=found,
                original_method_citation_exclusions=excluded,all_canonical_bowtie_family_mentions=other,
                xml_corpus_sha256=sha(json.dumps(hashes,sort_keys=True).encode()),
                scope="All 250 digest-verified source XMLs, canonical paragraphs, figure and table legends, embedded supplement text and original Bowtie method references. P124 separately names Bowtie2 and Bowtie 1.0.0 for different operations.")

if __name__ == "__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--xml-cache",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    result=scan(args.xml_cache)
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
