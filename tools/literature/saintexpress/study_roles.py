"""Check all frozen article XMLs and the canonical P032 SAINTexpress methods locator."""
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


def audit(xml_cache):
    rx = re.compile(r"(?<![\w])SAINT[\s-]*express(?![A-Za-z_])", re.I)
    docs = json.loads((ROOT/"docs/literature/omics-2023-2026/papers.json").read_bytes())
    matches, primary, fingerprints = {}, {}, {}
    for record in docs:
        pid = record["paper_id"]
        raw = gzip.decompress((xml_cache/(record["pmcid"]+".xml.gz")).read_bytes())
        digest = hashlib.sha256(raw).hexdigest()
        assert record["xml_sha256"] == digest
        fingerprints[pid] = digest
        tree = ET.fromstring(raw)
        if not rx.search(" ".join(tree.itertext())):
            continue
        body = [dict(section=r["section"], paragraph=r["paragraph_index"],
                     sha256=hashlib.sha256(r["text"].encode()).hexdigest())
                for r in paragraphs(tree) if rx.search(r["text"])]
        matches[pid] = dict(body=body, pmcid=record["pmcid"], doi=record["doi"], xml_sha256=digest)
        if body:
            primary[pid] = dict(matches[pid], primary=body[0])
    assert len(docs) == 250 and list(primary) == ["P032"]
    assert primary["P032"]["primary"]["sha256"] == "c611ed663da6512cd72637c8ddd52040d20f48ad6291a46c56efb2593c2402a0"
    return dict(status="PASS",frozen_papers=len(docs),direct_uses=len(primary),papers=primary,
                full_xml_name_matches=matches,
                ordered_corpus_sha256=hashlib.sha256(json.dumps(fingerprints,sort_keys=True).encode()).hexdigest(),
                reported=dict(release="3.6.1", input="MaxQuant protein spectral counts",
                              target="Interaction confidence relative to IgG controls", criterion="BFDR <= 0.05",
                              downstream="Cytoscape visualization; separate MSstats via artMS comparison on intensity data."),
                unresolved=["Exact original SAINT interaction, bait and prey files","Model command line and complete scoring universe",
                            "Historical physical run-to-position assignment within each published triplet."])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--xml-cache", type=Path, required=True)
    cli.add_argument("--out", type=Path, required=True)
    args = cli.parse_args()
    with args.out.open("x", encoding="utf-8", newline="\n") as out:
        json.dump(audit(args.xml_cache),out,indent=2)
        out.write("\n")
