"""Locate LDstore and LD store in the frozen 250-paper full-text cohort."""
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "tools/literature"))
from catalog_fixed_cohort import verify_fixed_cohort
from collect_omics_review import paragraphs

PATTERN = r"(?<![A-Za-z0-9_])(?:LD\s*store2?)(?![A-Za-z0-9_])"


def collect(cache):
    data = ROOT / "docs/literature/omics-2023-2026"
    papers = json.loads((data / "papers.json").read_bytes())
    verify_fixed_cohort(ROOT, data, papers)
    roles = json.loads(Path(__file__).with_name("paper_roles.json").read_bytes())
    records = {}
    for paper in papers:
        pid = paper["paper_id"]
        xml = gzip.decompress((cache / (paper["pmcid"] + ".xml.gz")).read_bytes())
        assert hashlib.sha256(xml).hexdigest() == paper["xml_sha256"], pid
        matches = [dict(paragraph_index=p["paragraph_index"], section=p["section"],
                        paragraph_sha256=hashlib.sha256(p["text"].encode()).hexdigest())
                   for p in paragraphs(ET.fromstring(xml)) if re.search(PATTERN, p["match_text"], re.I)]
        assert bool(matches) == (pid in roles), pid
        if not matches:
            continue
        use = next(v for v in paper["tools"] if v["tool_id"] == "ldstore")
        primary = next(v for v in matches if v["paragraph_index"] == use["evidence_paragraph_index"])
        assert primary["paragraph_sha256"] == use["evidence_paragraph_sha256"], pid
        records[pid] = dict(roles[pid], pmcid=paper["pmcid"], doi=paper["doi"], xml_sha256=paper["xml_sha256"],
                            edition="2.0", attribution="methods", primary=primary, paragraphs=matches)
    assert set(records) == {"P105", "P136", "P220"}
    return dict(checked_papers=len(papers), named_papers=len(records),
                named_paragraphs=sum(len(v["paragraphs"]) for v in records.values()), papers=records)
