"""Audit Yak in the 250 frozen JATS full texts, including citations and article methods."""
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

BASE = "5ebad7d66fbe7b795692ba8197efbe7a568fae37"
NAME = re.compile(r"(?<![a-z])yak(?![a-z])|lh3/yak", re.I)
FACTS = {
    "P164": ("v0.1-r66-dirty", "Build parental Illumina k-mer databases for Hifiasm; assess haplotype switch and Hamming errors of the base assemblies with yak trioeval. Verkko used Merqury parental databases."),
    "P235": ("v0.1", "Count parental short-read k-mers for trio-guided Hifiasm phasing of three HGSVC individuals. The remaining 54 HGSVC assemblies used pseudophasing.")
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


def audit(cache):
    papers = json.loads(subprocess.check_output(["git", "cat-file", "blob", BASE + ":" + META[0]], cwd=ROOT))
    applied, other, references = {}, {}, {}
    for paper in papers:
        data = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert sha(data) == paper["xml_sha256"]
        tree = ET.fromstring(data)
        pid = paper["paper_id"]
        matches = [p for p in paragraphs(tree) if NAME.search(p["text"])]
        refs = [r.get("id") for r in tree.findall(".//ref-list/ref") if NAME.search("".join(r.itertext()))]
        if refs:
            references[pid] = refs
        if matches:
            spans = [dict(index=p["paragraph_index"], section=p["section"], sha256=sha(p["text"].encode())) for p in matches]
            if pid in FACTS:
                version, role = FACTS[pid]
                applied[pid] = dict(doi=paper["doi"], pmcid=paper["pmcid"], xml_sha256=paper["xml_sha256"],
                                    paragraphs=spans, reported_version=version, role=role)
            else:
                other[pid] = spans
    assert len(papers) == 250 and set(applied) == set(FACTS)
    assert [v["index"] for v in applied["P164"]["paragraphs"]] == [33, 34]
    assert [v["index"] for v in applied["P235"]["paragraphs"]] == [4]
    return dict(frozen_catalog_commit=BASE, articles_checked=len(papers), applied=applied,
                other_body_matches=other, reference_matches=references)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--xml-cache", type=Path, required=True)
    parser.add_argument("--apply", action="store_true")
    args = parser.parse_args()
    path = ROOT / "docs/literature/yak/SOURCE-ROLES.json"
    data = (json.dumps(audit(args.xml_cache), ensure_ascii=False, indent=2) + "\n").encode()
    if args.apply and not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(data)
    assert path.read_bytes() == data
    print("Verified all 250 article digests and both applied Yak roles.")
