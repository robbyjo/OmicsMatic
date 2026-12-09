"""Reverify the 250 paper XML digests and the named contamMix methods passages."""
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


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    catalog = json.loads((ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes())
    source = json.loads((ROOT / "docs/literature/readv2/ADDITIONAL-ROLES.json").read_bytes())
    family = source["families"]["contammix"]
    pattern = re.compile(family["pattern"])
    hashes, uses = {}, {}
    for paper in catalog:
        pid = paper["paper_id"]
        raw = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        digest = sha(raw)
        if digest != paper["xml_sha256"] or pid in hashes:
            raise ValueError("The retained XML fingerprint differs for " + pid)
        hashes[pid] = digest
        matches = []
        for paragraph in paragraphs(ET.fromstring(raw)):
            match = pattern.search(paragraph["text"])
            if match:
                matches.append(dict(index=paragraph["paragraph_index"], section=paragraph["section"],
                                    matched_text=match.group(), sha256=sha(paragraph["text"].encode())))
        if matches:
            record = family["papers"][pid]
            if matches != record["passages"] or record["primary"] not in matches or record["xml_sha256"] != digest:
                raise ValueError("The retained methods evidence differs for " + pid)
            uses[pid] = dict(pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=digest,
                             reported_version=record["version"], primary=record["primary"], passages=matches,
                             role=record["use_summary"])
    if len(hashes) != 250 or set(uses) != set(family["papers"]) or set(uses) != {"P045", "P071"}:
        raise ValueError("The source cohort or set of named uses differs")
    return dict(status="PASS", screened=len(hashes), direct=sorted(uses),
                xml_corpus_sha256=sha(json.dumps(hashes, sort_keys=True).encode()),
                screening="Named variants in the indexed article body. Versions refer to the reported methods passages.",
                papers=uses)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("cache", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    result = audit(args.cache)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_bytes((json.dumps(result, indent=2, ensure_ascii=False) + "\n").encode())
    print("Verified", result["screened"], "papers and", len(result["direct"]), "contamMix methods passages.")
