"""Check all catalogued original articles for GSA-MiXeR applications and source citations."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs


ROOT = Path(__file__).resolve().parents[3]
NAME = re.compile(r"(?<!\w)mixer(?!\w)|gsa.{0,2}mixer", re.I)
METHOD = re.compile(r"10\.1038/s41588-024-01771-1|improved functional mapping of complex trait heritability", re.I)
EXPECTED = {"P035": ("related", [7, 15, 39, 51, 54, 83], []), "P113": ("unrelated", [68], []),
            "P131": ("applied", [15, 44], ["CR36"])}
DESCRIPTIONS = {"P035": "Ordinary univariate and bivariate MiXeR 1.3 for disorder polygenicity and overlap.",
                "P113": "Rocking mixer used for specimen preparation.",
                "P131": "GSA-MiXeR 2.1.1 modeled heritability enrichment for four European-ancestry disease–MDD factors and MDD alone. GO/SynGO and ATC were reported. MAGMA competitive P values provided a separate Bonferroni screen."}


def main(cache, output):
    catalog = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    xml_hashes = {}
    records = {}
    for paper in catalog:
        pid = paper["paper_id"]
        payload = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        xml_hashes[pid] = hashlib.sha256(payload).hexdigest()
        if xml_hashes[pid] != paper["xml_sha256"]:
            raise ValueError("Source changed: " + pid)
        tree = ET.fromstring(payload)
        hits = [p for p in paragraphs(tree) if NAME.search(p["text"])]
        citations = [r.get("id") for r in tree.findall(".//ref-list/ref") if METHOD.search(" ".join(r.itertext()))]
        if not hits and not citations:
            continue
        role, indices, refs = EXPECTED[pid]
        if [p["paragraph_index"] for p in hits] != indices or citations != refs:
            raise ValueError("Reinspect " + pid)
        records[pid] = {"role": role, "use": DESCRIPTIONS[pid], "doi": paper["doi"], "pmcid": paper["pmcid"],
                        "xml_sha256": xml_hashes[pid], "references": refs, "evidence": [
                            {"paragraph_index": p["paragraph_index"], "section": p["section"],
                             "paragraph_sha256": hashlib.sha256(p["text"].encode()).hexdigest()} for p in hits]}
    if len(catalog) != 250 or records.keys() != EXPECTED.keys():
        raise ValueError("Source corpus or roles changed")
    receipt = {"status": "PASS", "articles_checked": len(catalog), "curated_tool_uses": sum(len(p["tools"]) for p in catalog),
               "xml_corpus_sha256": hashlib.sha256(json.dumps(xml_hashes, sort_keys=True).encode()).hexdigest(),
               "method_doi": "10.1038/s41588-024-01771-1", "direct_applications": ["P131"], "source_roles": records}
    output.write_bytes((json.dumps(receipt, ensure_ascii=False, indent=2) + "\n").encode())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    main(args.xml_cache, args.out)
