"""Audit explicit Broad GTEx pipeline references in the 250 source-hashed archived JATS articles."""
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

BASE = "1dde61ab795712298f946f2fae25432092bd2228"
PATTERN = re.compile(r"\bGTEx[- ]pipeline|broadinstitute/gtex[-_]pipeline|aggregate_rsem_results|eqtl_prepare_expression", re.I)
ROLES = {
    "P157": {42: "Applied low-expression filtering and TMM to whole-blood human gene expression after study-specific QC.",
             44: "Applied a modified sQTL workflow, explicitly omitting GTEx WASP and z-score filters.",
             71: "Names the Broad repository in code availability.", 79: "Repeated code-availability statement."},
    "P182": {12: "Used the Broad aggregate_rsem_results.py script to combine RSEM gene counts in cartilage. The cited source links master and does not specify a version."},
    "P183": {25: "Describes annotation conventions underlying multiple resources, including GTEx. The article identifies separate analysis tools."},
}


def digest(value):
    return hashlib.sha256(value).hexdigest()


def audit(cache):
    papers = json.loads(subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + META[0]], cwd=ROOT))
    found, refs = {}, {}
    for paper in papers:
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert digest(raw) == paper["xml_sha256"]
        root = ET.fromstring(raw)
        pid = paper["paper_id"]
        matches = [p for p in paragraphs(root) if PATTERN.search(p["text"])]
        references = [r.get("id") for r in root.findall(".//ref-list/ref") if PATTERN.search("".join(r.itertext()))]
        if references:
            refs[pid] = references
        if matches:
            assert [p["paragraph_index"] for p in matches] == list(ROLES[pid])
            found[pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                              paragraphs=[dict(index=p["paragraph_index"], section=p["section"],
                                               sha256=digest(p["text"].encode()), role=ROLES[pid][p["paragraph_index"]]) for p in matches])
    assert len(papers) == 250 and set(found) == set(ROLES)
    return dict(frozen_catalog_commit=BASE, articles_checked=250, applied={p: found[p] for p in ("P157","P182")},
                contextual={"P183": found["P183"]}, reference_matches=refs)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache", type=Path, required=True)
    p.add_argument("--apply", action="store_true")
    a = p.parse_args()
    data = (json.dumps(audit(a.xml_cache), indent=2, ensure_ascii=False) + "\n").encode()
    path = ROOT / "docs/literature/gtex-pipeline/SOURCE-ROLES.json"
    if a.apply and not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(data)
    assert path.read_bytes() == data
    print("Verified two applied roles and one contextual mention across 250 archived full texts.")
