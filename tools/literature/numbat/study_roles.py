"""Check fixed-corpus source XML for Numbat mentions and the original method citation."""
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

TERM = re.compile(r"\bnumbat\b|haplotype.aware analysis of somatic copy number variations? from single.cell transcriptomes|10\.1038/s41587-022-01468-y|\b36163550\b|PMC10289836", re.I)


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
        if pp or refs:
            found[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=sha,
                              passages=[dict(index=p["paragraph_index"], section=p["section"],
                                             sha256=hashlib.sha256(p["text"].encode()).hexdigest()) for p in pp],
                              method_references=refs)
    assert len(hashes) == 250
    found["P117"]["role"] = "Applied Numbat to one adult adrenal donor for clonal copy-number inference, tissue localization and cluster composition."
    return dict(status="PASS", articles=len(hashes), source_roles=found,
                xml_corpus_sha256=hashlib.sha256(json.dumps(hashes, sort_keys=True).encode()).hexdigest(),
                scope="Canonical full-text paragraphs and reference lists searched for package name, method title, DOI, PMID and PMCID.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--xml-cache", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(scan(args.xml_cache), indent=2) + "\n")
