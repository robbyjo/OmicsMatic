"""Verify Image Studio name occurrences in the 250 source XMLs and bind the curated paper roles."""
import argparse
import gzip
import hashlib
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from collect_omics_review import paragraphs

NAME = re.compile(r"\bImage\s*Studio(?:\s+Lite)?\b", re.I)
ROLES = {
    "P001": ("Measured gel-band intensities and normalized against a loading control. Subsequent statistical analysis used Prism.", False, True),
    "P018": ("Analyzed Western bands and used background-lane fluorescence for normalization. The authors also normalized CCN1 to actin within each blot and the CCN1 group to the tdT group on each membrane.", False, True),
    "P020": ("Reported scanning and visualizing immunoblots with Odyssey CLx and ImageStudio Lite 5.2.5.", True, False),
    "P057": ("Bibliographic observation of gel-band quantification with Image Studio Lite 5.2.", False, True),
    "P144": ("Reported immunoblot analysis using an Odyssey CLx imager and Image Studio Lite. The paper did not specify its native band calculation or reference channel.", None, None),
    "P174": ("Quantified Western-blot protein levels in the Drosophila methods section. Statistical analysis used Prism 6.", False, True)
}


def digest(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    catalog = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    prior = json.loads((ROOT / "docs/literature/bwa-meth/ADDITIONAL-ROLES.json").read_bytes())
    old = prior["applications"]["image-studio"]
    hashes, found = {}, {}
    for paper in catalog:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        h = digest(raw)
        if h != paper["xml_sha256"] or pid in hashes:
            raise ValueError("Source XML hash or paper ID differs: " + pid)
        hashes[pid] = h
        hits = []
        for paragraph in paragraphs(ET.fromstring(raw)):
            hit = NAME.search(paragraph["text"])
            if hit:
                hits.append(dict(index=paragraph["paragraph_index"], section=paragraph["section"],
                                 matched_text=hit.group(), sha256=digest(paragraph["text"].encode())))
        if not hits:
            continue
        record = old[pid]
        if hits != record["passages"] or record["xml_sha256"] != h or record["primary"] not in hits:
            raise ValueError("Retained passage evidence differs: " + pid)
        role, acquisition, quantified = ROLES[pid]
        found[pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=h,
                          primary=record["primary"], passages=hits, reported_version=record["version"],
                          role=role, acquisition_reported=acquisition, quantification_reported=quantified)
    if len(hashes) != 250 or set(found) != set(old) or set(found) != set(ROLES):
        raise ValueError("Unexpected number of source papers or direct named uses")
    return dict(status="PASS", screened=250, direct=sorted(found),
                xml_corpus_sha256=digest(json.dumps(hashes, sort_keys=True).encode()),
                screening="Unchanged complete deposited XML hashes; named variants in indexed article body paragraphs. Flags refer to the named tool passage. Null means the passage did not distinguish the operation; false means it did not report that use.",
                papers=found)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    result = json.dumps(audit(args.cache), indent=2, ensure_ascii=False) + "\n"
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_bytes(result.encode())
