"""Reconstruct binary design rows from the two published FTO tables (standard library only).
Run: python logistf_study.py --sources PATH_WITH_BOTH_PMC_XMLS --out NEW_DIRECTORY
The rows are anonymous count expansions; they carry no original individual identifiers.
"""
import argparse
import csv
from hashlib import sha256
import json
from pathlib import Path
import xml.etree.ElementTree as ET


def source_table(sources, accession, expected, table_id):
    raw = (sources / (accession + ".1.xml")).read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError(f"Unexpected original XML digest for {accession}")
    tree = ET.fromstring(raw)
    node = tree.find(f".//table-wrap[@id='{table_id}']")
    if node is None:
        raise ValueError(f"Missing table {table_id}")
    return [[" ".join("".join(c.itertext()).split()) for c in row] for row in node.findall(".//tr")]


def prepare(sources, out):
    indian = source_table(sources, "PMC3472993", "305e734b4bfca6cd676d02f6f24a94798a83a87aed31f51b77e06aa5f3e232fe", "pone-0047772-t002")
    spanish = source_table(sources, "PMC3866940", "6d41d40cdd13f24f2044945a3777c0b73d61e5ffa973ccc265ec980d2efd1f2f", "T2")
    assert indian[0][1] == "rs9939609" and indian[1][1:4] == ["TT", "TA", "AA"]
    studies = []
    counts = {r[0]: [int(cell.split()[0]) for cell in r[1:4]] for r in indian if r[0] in ("NW children", "OW/OB children")}
    studies.append(("india", "rs9939609", counts["NW children"], counts["OW/OB children"]))
    for key, alleles in [("rs9939609","T/A"), ("rs12445162","G/A")]:
        raw, = [row for row in spanish if row[0] == key]
        assert raw[1] == alleles
        studies.append(("spain", key, list(map(int,raw[5:8])), list(map(int,raw[2:5]))))
    out.mkdir(parents=True, exist_ok=False)
    roster = []
    for cohort, variant, controls, cases in studies:
        for model in (["recessive"] if variant == "rs12445162" else ["additive","categorical"]):
            columns = {"recessive":["AA"],"additive":["A_dosage"],"categorical":["TA","AA"]}[model]
            name = f"{cohort}-{variant}-{model}"
            dest = out / (name + ".tsv")
            with dest.open("w", newline="", encoding="utf-8") as f:
                writer = csv.writer(f,delimiter="\t",lineterminator="\n")
                writer.writerow(["outcome",*columns])
                for outcome, totals in enumerate((controls,cases)):
                    for dosage, count in enumerate(totals):
                        coding = {"additive":[dosage],"categorical":[int(dosage==1),int(dosage==2)],"recessive":[int(dosage==2)]}[model]
                        writer.writerows([[outcome,*coding]] * count)
            roster.append(dict(name=name,predictors=columns,controls=controls,cases=cases,
                               rows=sum(controls)+sum(cases),input_sha256=sha256(dest.read_bytes()).hexdigest()))
    (out/"designs.json").write_text(json.dumps(roster,indent=2)+"\n",encoding="utf-8")
    return roster


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sources",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args = parser.parse_args()
    prepare(args.sources,args.out)
