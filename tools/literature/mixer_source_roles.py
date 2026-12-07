"""Audit MiXeR, its method references, GSA-MiXeR and unrelated instrument mentions in the 250-paper corpus."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import xml.etree.ElementTree as ET

from collect_omics_review import paragraphs

ROOT = Path(__file__).resolve().parents[2]
NAME = re.compile(r"(?<!\w)mixer(?!\w)|bivariate causal mixture model", re.I)
CITATION = re.compile(r"10\.1038/s41467-019-10310-0|bivariate causal mixture model quantifies", re.I)
ROLES = {
    "P035": ([7, 15, 39, 51, 54, 83], ["CR6"], "applied",
             "Used univariate fits and power criteria to choose eight psychiatric disorders, then bivariate fits to estimate shared and trait-specific causal variation across 28 disorder pairs."),
    "P113": ([68], [], "unrelated", "Rocking mixer used for specimen preparation."),
    "P131": ([15, 44], [], "related", "Used GSA-MiXeR for gene-set enrichment; its model and command are tracked separately."),
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    papers = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    checks, roles = {}, {"applied": {}, "related": {}, "unrelated": {}}
    for paper in papers:
        pid = paper["paper_id"]
        xml = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        checks[pid] = digest(xml)
        if checks[pid] != paper["xml_sha256"]:
            raise ValueError("Changed source XML for " + pid)
        root = ET.fromstring(xml)
        hits = [p for p in paragraphs(root) if NAME.search(p["text"])]
        refs = [r.get("id") for r in root.findall(".//ref-list/ref") if CITATION.search(" ".join(r.itertext()))]
        if not hits and not refs:
            continue
        expected, citations, kind, description = ROLES[pid]
        if [p["paragraph_index"] for p in hits] != expected or refs != citations:
            raise ValueError("Review evidence for " + pid)
        if pid == "P035" and not ("1.3" in hits[2]["text"] and "12,000" in hits[2]["text"]):
            raise ValueError("Direct study settings changed")
        roles[kind][pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=checks[pid],
                                references=refs, role=description,
                                evidence=[dict(paragraph_index=p["paragraph_index"], section=p["section"],
                                               paragraph_sha256=digest(p["text"].encode())) for p in hits])
    if len(checks) != 250 or set().union(*roles.values()) != set(ROLES):
        raise ValueError("Fixed corpus or admitted roles changed")
    return dict(status="PASS", articles_checked=len(checks),
                xml_corpus_sha256=digest(json.dumps(checks, sort_keys=True).encode()), **roles, new_tool_observations=0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    destination = ROOT / "docs/literature/mixer/SOURCE-ROLES.json"
    output = (json.dumps(audit(args.xml_cache), indent=2) + "\n").encode()
    if args.write:
        destination.parent.mkdir(exist_ok=True, parents=True)
        destination.write_bytes(output)
    if destination.read_bytes() != output:
        raise SystemExit("Published source evidence differs")
