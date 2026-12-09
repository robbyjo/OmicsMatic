"""Verify the P078 GERMLINE2 attribution against all 250 fixed source XML files."""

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
from collect_omics_review import paragraphs, words


def digest(s):
    return hashlib.sha256(s).hexdigest()


def audit(cache):
    items = json.loads(
        (ROOT / "docs/literature/omics-2023-2026/papers.json").read_bytes()
    )
    identities = []
    hits = []
    papers = {}
    name = re.compile(r"\bGERMLINE\s*2\b", re.I)
    for paper in items:
        pid = paper["paper_id"]
        data = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        checksum = digest(data)
        if checksum != paper["xml_sha256"]:
            raise ValueError("Unexpected fixed-source XML for " + pid)
        identities.append((pid, checksum))
        root = ET.fromstring(data)
        if name.search(words(root)):
            hits.append(pid)
        matches = [p for p in paragraphs(root) if name.search(p["match_text"])]
        if not matches:
            continue
        if pid != "P078" or len(matches) != 1:
            raise ValueError("Review an unexpected GERMLINE2 mention in " + pid)
        (para,) = matches
        (observation,) = [x for x in paper["tools"] if x["tool_id"] == "germline2"]
        (classic,) = [x for x in paper["tools"] if x["tool_id"] == "germline-ibd"]
        h = digest(para["text"].encode())
        if (
            h != observation["evidence_paragraph_sha256"]
            or h != classic["evidence_paragraph_sha256"]
        ):
            raise ValueError("Indexed methods evidence has changed")
        refs = [
            words(p)
            for p in root.findall(".//p")
            if "github.com/gusevlab/germline2" in words(p)
        ]
        if (
            len(refs) != 1
            or "GERMLINE2 (v.1.0)" not in refs[0]
            or "GERMLINE (1.5.3)" not in refs[0]
        ):
            raise ValueError("Study-reported versions changed")
        papers[pid] = dict(
            pmcid=paper["pmcid"],
            doi=paper["doi"],
            xml_sha256=checksum,
            primary=dict(
                index=para["paragraph_index"],
                section=para["section"],
                sha256=h,
                matched_text="Germline2",
            ),
            availability_sha256=digest(refs[0].encode()),
            reported_version="1.0",
            original_repository="https://github.com/gusevlab/germline2",
            role="Benchmarked phased identity-by-descent segment detection in downsampled human ancient genomes.",
            reported_result="Supplementary Note 10 reports zero inter-individual calls in the tested Afanasievo samples.",
            benchmark_individuals=["I2105", "I3950", "I5273", "I5279"],
            truth_segments=134,
            per_run_germline2_arguments=None,
            per_replicate_germline2_calls=None,
            classic_comparator=dict(
                label="germline-ibd",
                version="1.5.3",
                scope="Separate caller. Its mismatch and extension switches are discussed separately in Supplementary Note 10.",
            ),
        )
    if len(items) != 250 or set(papers) != {"P078"}:
        raise ValueError("Unexpected source census")
    return dict(
        status="PASS",
        screened=len(items),
        direct=sorted(papers),
        papers=papers,
        broad_full_text_hits=hits,
        xml_corpus_sha256=digest(
            json.dumps(identities, separators=(",", ":")).encode()
        ),
        screening="Case-insensitive GERMLINE 2 and GERMLINE2 in the complete article and citation-stripped indexed paragraphs, with separate software-version verification from Code availability.",
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xml-cache", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    result = audit(a.xml_cache)
    if a.out.exists() and json.loads(a.out.read_bytes()) != result:
        raise ValueError("Existing study attribution differs")
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8", newline="\n"
    )
    print("Verified", result["screened"], "articles and the explicit P078 attribution.")
