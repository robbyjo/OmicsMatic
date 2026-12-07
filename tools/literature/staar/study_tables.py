"""Extract only released P154 aggregate records and the originating TOPMed paper's measured annotation-mask results."""
import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import io
import re
import zipfile
import xml.etree.ElementTree as ET


def worksheets(data):
    """Read OOXML scalar cell values without resaving the original workbooks."""
    with zipfile.ZipFile(io.BytesIO(data)) as book:
        strings = []
        if "xl/sharedStrings.xml" in book.namelist():
            for element in ET.fromstring(book.read("xl/sharedStrings.xml")):
                strings.append("".join(node.text or "" for node in element.iter() if node.tag.endswith("}t")))
        sheets = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
        relationships = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
        targets = {node.get("Id"): node.get("Target") for node in relationships}
        for sheet in sheets:
            rid = sheet.get("{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id")
            target = targets[rid]
            target = target.lstrip("/") if target.startswith("/") else "xl/" + target
            rows = []
            for row in ET.fromstring(book.read(target)).findall(".//{*}sheetData/{*}row"):
                cells = {}
                for cell in row.findall("{*}c"):
                    col = re.match(r"[A-Z]+",cell.get("r")).group()
                    v = cell.findtext("{*}v")
                    if cell.get("t") == "s":
                        v = strings[int(v)]
                    if v is not None:
                        cells[col] = v
                if cells:
                    rows.append(cells)
            yield sheet.get("name"), rows


def dump(path,fields,rows):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(a):
    a.out.mkdir(parents=True,exist_ok=True)
    source={sh.split("|")[0].strip():rows for sh,rows in worksheets(a.paper.read_bytes())}
    traits={r["A"]:r for r in source["Table S4"][1:]}
    d=source["Table S6"][1:];rep=source["Table S7"][1:]
    replication={(r["A"],r["D"]) for r in rep}
    assert len({(r["A"],r["C"]) for r in d})==len(d)
    mismatches=[(r["A"],r["C"]) for r in d if (r["F"]=="1")!=((r["A"],r["C"]) in replication)]
    subsets={}
    for tag,trained in [("trained","1"),("held_out","0")]:
        group={name for name,r in traits.items() if r["I"]=="Quantitative" and r["F"]==trained}
        rows=[r for r in d if r["A"] in group]
        grouped=Counter(traits[r["A"]]["H"] for r in rows)
        subsets[tag]={"traits":len(group),"published_DeepRVAT_rows":len(rows),"reported_replication_flags":sum(r["F"]=="1" for r in rows),
                      "matched_replication_pairs":sum((r["A"],r["C"]) in replication for r in rows),"category_counts":dict(grouped)}
    term="Supplementary Table 5"
    top=next(rows for sh,rows in worksheets(a.topmed.read_bytes()) if sh==term)
    cases=[]; eligible=[]; trait=None
    for row in top[2:]:
        trait=row.get("A",trait)
        record=dict(trait=trait,gene=row["B"],mask=row["D"],observed_snv_count=int(row["E"]),pval=row["I"])
        cases.append(record)
        if record["observed_snv_count"]>=10: eligible.append(record)
    fields=["trait","gene","mask","observed_snv_count","pval"]
    dump(a.out/"topmed-s5-certified.tsv",fields,eligible)
    dump(a.out/"binary-case-counts.tsv",["trait","cases","controls"],
         (dict(trait=k,cases=r["D"].split("/")[0],controls=r["D"].split("/")[1]) for k,r in traits.items() if r["I"]=="Binary"))
    assert len(cases)==21 and all(0<float(r["pval"])<5e-7 for r in cases)
    report=dict(status="PASS",P154={"Table_S4_traits":len(traits),"binary_traits":sum(r["I"]=="Binary" for r in traits.values()),
         "Table_S6_rows":len(d),"Table_S7_rows":len(rep),"Table_S7_distinct_trait_gene_pairs":len(replication),
         "Table_S7_external_studies":dict(Counter(r["B"] for r in rep)),"printed_flag_vs_exact_Ensembl_join_differences":len(mismatches),
         "quantitative_phenotype_groups":subsets},
         independent_TOPMed_S5={"cohort":"TOPMed discovery, n=12,316","published_selected_unconditional_rows":len(cases),
         "certified_EAC_at_least_10_rows":len(eligible),"traits":sorted({r["trait"] for r in eligible}),
         "trait_gene_pairs":len({(r["trait"],r["gene"]) for r in eligible}),"reported_categories":dict(Counter(r["mask"] for r in eligible)),
         "omitted_bounds":len(cases)-len(eligible),"lower_bound":"Each observed SNV contributes at least one alternative allele in this published set. SNV count proves eligibility only if it reaches 10. The exact allele total is unavailable."})
    (a.out/"STUDY-TABLES.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for arg in ("paper","topmed","out"):p.add_argument("--"+arg,type=Path,required=True)
    main(p.parse_args())
