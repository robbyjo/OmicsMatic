"""Recheck legacy SnapATAC and SnapATAC2 separately in the fixed 250 JATS records."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs
from fgbio_catalog import META, ROOT

BASE = "8cd6bbac5b76f68474a7b1d342da7429f8528323"
NAME = re.compile(r"SnapATAC|10\.1038/s41467-021-21583-9|single nucleus analysis of accessible chromatin landscapes", re.I)
ORIGINAL = re.compile(r"SnapATAC(?!2)", re.I)
FACTS = {
    "P043": ("Global 5-kb accessibility-bin UMAP of nuclei from the adult mouse brain in Fig. 1c.",
             "Legacy release unspecified. The paper assigns 500-bp iterative clustering, fragment/QC processing, and gene activity to SnapATAC2."),
    "P153": ("Benchmark regression-based enhancer–gene links against other approaches and compare performance across biological datasets.",
             "Authors report SnapATAC v1.0.0. Their notebooks include both an explicit candidate-pair logistic model and a separate K562 Xu default window-based implementation.")
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def check(cache):
    papers = json.loads(subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + META[0]], cwd=ROOT))
    applied, other, refs_only = {}, {}, {}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert digest(raw) == paper["xml_sha256"]
        root = ET.fromstring(raw)
        pid = paper["paper_id"]
        hits = [v for v in paragraphs(root) if NAME.search(v["text"])]
        refs = [r.get("id") for r in root.findall(".//ref-list/ref") if NAME.search("".join(r.itertext()))]
        if not hits:
            if refs:
                refs_only[pid] = refs
            continue
        original = [v for v in hits if ORIGINAL.search(v["text"])]
        locations = [{"index": v["paragraph_index"], "section": v["section"], "sha256": digest(v["text"].encode())} for v in hits]
        record = {"doi": paper["doi"], "pmcid": paper["pmcid"], "xml_sha256": paper["xml_sha256"],
                  "paragraphs": locations, "original_named_in": [v["paragraph_index"] for v in original], "reference_ids": refs}
        if original:
            role, scope = FACTS[pid]
            record.update(role=role, scope=scope)
            applied[pid] = record
        else:
            record["scope"] = "Explicit application of SnapATAC2 only."
            other[pid] = record
    assert len(papers) == 250 and set(applied) == set(FACTS) and set(other) == {"P099"}
    assert applied["P043"]["original_named_in"] == [6] and applied["P153"]["original_named_in"] == [11, 19]
    return {"frozen_catalog_commit": BASE, "articles_checked": len(papers), "legacy_applied": applied,
            "other_named_family": other, "reference_only": refs_only,
            "note": "The source archive also names SnapATAC v1.0.0 in the P153 code availability statement outside the body-paragraph index."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    path = ROOT / "docs/literature/snapatac-legacy/SOURCE-ROLES.json"
    data = (json.dumps(check(args.xml_cache), indent=2, ensure_ascii=False) + "\n").encode()
    if args.apply and not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(data)
    assert path.read_bytes() == data
    print("Verified both legacy applications and the SnapATAC2-only article across 250 archived full texts.")
