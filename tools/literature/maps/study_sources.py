"""Locate explicit MAPS chromatin-caller uses and verify every fixed original JATS record."""
import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from xml.etree import ElementTree as ET

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from collect_omics_review import paragraphs
from fgbio_catalog import META, ROOT

BASE = "7fe035c6e061e7f920334db876409df4e78e3200"
NAME = re.compile(r"(?<![A-Za-z0-9])MAPS(?![A-Za-z])|(?i:model.based analysis of long.range chromatin interactions)")
ROLES = {
    "P003": (89, "Used 10-kb MAPS defaults for H3K4me3 PLAC-seq loop calls in H1-hESC and HFFc6. Merged these calls with the separate 5-kb ChiaSig-Peakachu analysis."),
    "P046": (37, "Called 2-kb H3K4me3-mediated interactions within 2 Mb in four cortical glial populations using a shared anchor set and a Poisson regression."),
}


def audit(xml_cache):
    papers = json.loads(subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + META[0]], cwd=ROOT))
    applied, references = {}, {}
    for paper in papers:
        pid = paper["paper_id"]
        raw = gzip.decompress((xml_cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert sha256(raw).hexdigest() == paper["xml_sha256"]
        root = ET.fromstring(raw)
        hits = [x for x in paragraphs(root) if NAME.search(x["text"])]
        refs = [x.get("id") for x in root.findall(".//ref-list/ref") if NAME.search("".join(x.itertext()))]
        if refs:
            references[pid] = refs
        if hits:
            index, role = ROLES[pid]
            assert [x["paragraph_index"] for x in hits] == [index]
            row = hits[0]
            applied[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                                paragraphs=[dict(index=index, section=row["section"], sha256=sha256(row["text"].encode()).hexdigest(), role=role)])
    assert len(papers) == 250 and set(applied) == set(ROLES) and references == {"P003":["CR148"], "P046":["CR87"]}
    return dict(frozen_catalog_commit=BASE, articles_checked=len(papers), applied=applied, reference_matches=references, contextual={})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache", type=Path, required=True)
    p.add_argument("--apply", action="store_true")
    a = p.parse_args()
    path = ROOT / "docs/literature/maps/SOURCE-ROLES.json"
    result = (json.dumps(audit(a.xml_cache), indent=2, ensure_ascii=False) + "\n").encode()
    if a.apply and not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(result)
    assert path.read_bytes() == result
    print("Verified 250 archived articles and both MAPS uses.")
