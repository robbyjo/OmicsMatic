"""Audit the frozen omics corpus for named biobambam software, executable names and its methods citation."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

NAME = re.compile(r"bio[ -]?bam[ -]?bam(?:2)?|bamadapter(?:find|clip)|bamstreamingmarkduplicates|bammarkduplicates(?:2)?|bamsormadup|bamcollate2|bam12auxmerge|10\.1186/1751-0473-9-13", re.I)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    pins = {}
    found = {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        pins[pid] = digest(raw)
        assert pins[pid] == paper["xml_sha256"], pid
        tree = ET.fromstring(raw)
        if not NAME.search(" ".join("".join(tree.itertext()).split())):
            continue
        ps = []
        for p in paragraphs(tree):
            match = NAME.search(p["text"])
            if match:
                ps.append(dict(section=p["section"], paragraph_index=p["paragraph_index"], matched_text=match.group(), sha256=digest(p["text"].encode())))
        refs = [r.get("id") for r in tree.findall(".//ref-list/ref") if NAME.search("".join(r.itertext()))]
        found[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=pins[pid], paragraphs=ps, citations=refs)
    return pins, found


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    pins, found = audit(args.xml_cache)
    assert len(pins) == 250 and set(found) == {"P056","P082","P146"}
    roles = {
        "P056": ("2.0.79", "Mouse paired hybridization-capture reads. The authors attribute adapter clipping and PCR duplicate marking to biobambam2. BWA-MEM 0.7.17 aligned to GRCm38. The separately reported human cohort, amplicons and shallow whole-genome data do not establish additional uses."),
        "P082": ("2.0.76", "Human paired Strand-seq reads were aligned to GRCh38 and duplicate reads were marked using biobambam. The versioned code-availability list identifies biobambam2 2.0.76. The downstream structural-variant analysis retained nonduplicate reads at MAPQ of at least 10."),
        "P146": (None, "Human SureSelect All Exon v5 paired whole-exome reads were aligned to hg38, then PCR duplicates were marked with biobambam. Picard 1.131 computed duplicate statistics. The Methods and released analysis scripts do not specify a biobambam edition.")
    }
    for pid, record in found.items():
        record["primary"] = record["paragraphs"][0]
        record["version"], record["role"] = roles[pid]
        record["edition_2_confirmed"] = pid != "P146"
        record["replay"] = "Selected public mouse capture run" if pid == "P056" else "Bibliographic source attribution"
    assert [r["paragraph_index"] for r in found["P082"]["paragraphs"]] == [33,64,71]
    assert all(len(z["citations"]) == 1 for z in found.values())
    output = dict(status="PASS", frozen_papers=len(pins), direct_uses=2,
                  family_direct_uses=3, edition_unresolved=["P146"],
                  papers=found, xml_corpus_sha256=digest(json.dumps(pins,sort_keys=True,separators=(",",":")).encode()),
                  census="Search all XML text for package names, characteristic binary names and cited method DOI. Verify each match by its actual Methods use. The repeated P082 version list counts once. Direct uses counts confirmed second-edition uses; P146 contributes separately to family_direct_uses.")
    args.out.parent.mkdir(parents=True,exist_ok=True)
    args.out.write_text(json.dumps(output,indent=2)+"\n",encoding="utf-8",newline="\n")
