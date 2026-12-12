"""Check the observed P062 figure fractions and deposited GEO file types.

Restore the three generation-pinned inputs listed in ORIGINAL-P062.json first.
Only software-side checks and source inventory counts are emitted.
"""
import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile


def audit(folder, record):
    sources = {obj["name"]: folder / obj["name"] for obj in record["references"]}
    for obj in record["references"]:
        data = sources[obj["name"]].read_bytes()
        if len(data) != obj["bytes"] or hashlib.sha256(data).hexdigest() != obj["sha256"]:
            raise ValueError(f"Restore the recorded generation of {obj['name']}")
    article = ElementTree.parse(sources["PMC13668712.1.xml"])
    assert article.findtext(".//article-id[@pub-id-type='doi']") == record["doi"]
    methods = " ".join(" ".join(p.itertext()) for p in article.iter("p"))
    assert "generalized estimating equation test was performed using statsmodels v.0.14.5" in methods

    observed = {}
    with ZipFile(sources["41586_2026_10964_MOESM13_ESM.xlsx"]) as workbook:
        shared = ElementTree.fromstring(workbook.read("xl/sharedStrings.xml"))
        strings = ["".join(t.text or "" for t in item.findall(".//{*}t")) for item in shared]
        sheets = ElementTree.fromstring(workbook.read("xl/workbook.xml")).find("{*}sheets")
        paths = ElementTree.fromstring(workbook.read("xl/_rels/workbook.xml.rels"))
        targets = {rel.attrib["Id"]: rel.attrib["Target"] for rel in paths}
        for panel in record["observed_data"]:
            sheet = next(s for s in sheets if s.attrib["name"] == panel["worksheet"])
            rid = sheet.attrib["{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"]
            target = targets[rid].lstrip("/")
            if not target.startswith("xl/"):
                target = "xl/" + target
            rows = ElementTree.fromstring(workbook.read(target)).findall(".//{*}row")
            labels = [strings[int(c.findtext("{*}v"))] for c in rows[1].findall("{*}c")]
            assert labels == panel["groups"]
            assert len(rows) - 2 == panel["mice_per_group"]
            count = 0
            for row in rows[2:]:
                values = [float(c.findtext("{*}v")) for c in row.findall("{*}c")]
                assert len(values) == len(labels) and all(0 < v < 1 for v in values)
                count += len(values)
            assert count == panel["measurements"]
            observed[panel["worksheet"]] = count
    geo = sources["GSE292137-samples-quick.soft"].read_text(encoding="utf-8").splitlines()
    titles = [s for s in geo if s.startswith("!Sample_title = ")]
    files = [s.rsplit("_", 1)[-1] for s in geo if s.startswith("!Sample_supplementary_file")]
    assert len(titles) == record["geo"]["sample_count"]
    assert sum("Hippocampus of " in s for s in titles) == record["geo"]["early_age_samples_for_panel_5a"]
    assert dict(Counter(files)) == record["geo"]["supplementary_files_per_class"]
    return {"status": "PASS", "panel_measurements": observed, "GEO_samples": len(titles),
            "GEO_supplementary_files": len(files), "study_fit": "skipped"}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs", type=Path, required=True, help="directory containing restored public inputs")
    parser.add_argument("--record", type=Path, required=True, help="path to ORIGINAL-P062.json")
    args = parser.parse_args()
    print(json.dumps(audit(args.inputs, json.loads(args.record.read_bytes())), indent=2))
