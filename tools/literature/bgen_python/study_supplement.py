"""Link measured reference-panel control genes with the P154 paper's reported Summary Table 9."""
import argparse
import hashlib
import json
import re
import zipfile
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["workbook","genes","out"]:p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    digest=hashlib.sha256(a.workbook.read_bytes()).hexdigest()
    assert digest=="9d788fe7a1b88001d3acd6db689bff876d8c94bb09124f81855e2bd36818b0c1"
    with zipfile.ZipFile(a.workbook) as z:
        strings=["".join(s.itertext()) for s in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        sheets=ET.fromstring(z.read("xl/workbook.xml")).findall(".//{*}sheet")
        index, tab=next((i+1,s.attrib["name"]) for i,s in enumerate(sheets) if s.attrib["name"].startswith("Table S9"))
        records=[]
        for row in ET.fromstring(z.read(f"xl/worksheets/sheet{index}.xml")).findall(".//{*}row"):
            d={}
            for cell in row.findall("{*}c"):
                val=cell.findtext("{*}v")
                if val is not None:d[re.match("[A-Z]+",cell.attrib["r"])[0]]=strings[int(val)] if cell.get("t")=="s" else val
            if d.get("C","").startswith("ENSG"):
                records.append((int(row.attrib["r"]),d))
    assert len(records)==1153
    panel=json.loads(a.genes.read_text())["source_by_gene"]
    selected={}
    for name,entry in panel.items():
        reported=[(i,r) for i,r in records if r["C"].split(".")[0]==entry["ensembl"].split(".")[0]]
        assert all(r["B"]==name for i,r in reported)
        selected[name]={"gene_id":entry["ensembl"],"reported_rows":len(reported),"matched_physical_rows":[i for i,r in reported],
                        "reported_traits":[r["A"] for _,r in reported]}
    a.out.write_text(json.dumps({"status":"PASS","source":"10.1038/s41588-024-01919-z","worksheet":tab,"workbook_sha256":digest,
     "all_reported_significant_pairs":len(records),"selected_gene_matches":selected,"count_selected_rows":sum(r["reported_rows"] for r in selected.values()),
     "interpretation":"Reported gene-trait associations in the protected UK Biobank cohort. These public summary rows identify the benchmark genes and cannot reconstruct participants' original impairment scores."},indent=2)+"\n")


if __name__=="__main__":
    main()
