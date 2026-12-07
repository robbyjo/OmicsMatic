"""Audit the complete original fetal cell metadata, published gene ranks and matched secondary cell IDs."""
import argparse
import collections
import csv
import json
from pathlib import Path
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile

from fetal_references import ARCHIVES, sha


def columns(tag):
    index = 0
    for char in re.match(r"[A-Z]+",tag).group():
        index = index*26 + ord(char)-64
    return index


def workbook(path):
    ns = {"m":"http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
    with zipfile.ZipFile(path) as z:
        wb = ET.fromstring(z.read("xl/workbook.xml"))
        sheets=[e.get("name") for e in wb.findall(".//m:sheet",ns)]
        shared = ["".join(item.itertext()) for item in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("m:si",ns)]
        tree = ET.fromstring(z.read("xl/worksheets/sheet2.xml"))
    def decode(row):
        r={}
        for e in row.findall("m:c",ns):
            value=e.findtext("m:v","",ns)
            if value:
                r[columns(e.attrib["r"])]=shared[int(value)] if e.get("t")=="s" else value
        return r
    rows=iter(tree.findall(".//m:row",ns))
    hdr=decode(next(rows))
    starts=[i for i,k in hdr.items() if k=="Cluster"]
    names=["Cluster","Gene","Rank","Percent_of_Cells"]
    if len(starts)!=16 or any([hdr[i+j] for j in range(4)]!=names for i in starts): raise ValueError("Unexpected published columns")
    groups=collections.defaultdict(set)
    proportions=[]
    for element in rows:
        row=decode(element)
        for i in starts:
            gene=row.get(i+1)
            if not gene: continue
            label=row[i]
            symbol = re.search(r"\(([^()]*)\)$", label)
            cluster = symbol.group(1) if symbol else label
            groups[cluster].add(gene)
            proportions.append(float(row[i+3]))
    return dict(sheet_names=sheets, expressed_gene_columns=names,
                observed_cluster_gene_values=len(proportions),distinct_genes=len(set.union(*groups.values())),
                genes_reported_in_every_cluster=len(set.intersection(*groups.values())),
                cluster_gene_counts={k:len(v) for k,v in sorted(groups.items())},
                observed_detection_percentage_range=[min(proportions),max(proportions)],
                published_minimum_detection_percent=10, mean_expression_columns_available=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,required=True)
    p.add_argument("--study-table",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    root=args.inputs
    for name,(h,u) in ARCHIVES.items():
        if sha(root/name)!=h: raise ValueError("Incorrect source: "+name)
    with (root/"original-cell-labels.csv").open(encoding="utf-8-sig") as f:
        original=list(csv.DictReader(f))
    ids={r["Cell"]:r for r in original}
    if len(ids)!=len(original): raise ValueError("Duplicate original barcode")
    with (root/"meta.tsv").open() as f:
        reader=csv.DictReader(f,delimiter="\t")
        full=0; part=[]
        for row in reader:
            full+=1
            if row["Dataset"]=="Polioudakis2019": part.append(row)
    seen={r["cellId"]:r for r in part}
    if len(seen)!=len(part) or not seen.keys()<=ids.keys(): raise ValueError("Incomplete or ambiguous original ID join")
    group=lambda records,k:dict(sorted(collections.Counter(r[k] for r in records).items()))
    matched=[ids[r["cellId"]] for r in part]
    counts=[(int(o["Number_UMI"]),float(s["nCount_RNA"])) for o,s in zip(matched,part)]
    donors=sum(r["Indvd"].split("_")[-1]==ids[r["cellId"]]["Donor"] for r in part)
    with args.study_table.open() as f:
        study=list(csv.DictReader(f,delimiter="\t"))
    fetal=[r for r in study if r["stage"]=="fetal"]
    target=[r for r in fetal if r["dataset"].lower().startswith("poli")]
    data=dict(status="VERIFIED_SOURCE_LIMIT",primary_atlas="10.1016/j.neuron.2019.06.011",
        secondary_atlas="10.1038/s41593-025-01933-2",study="10.1038/s41586-025-09820-3",
        original_labels=dict(rows=len(original),unique_barcodes=len(ids),donors=group(original,"Donor"),clusters=group(original,"Cluster")),
        secondary_match=dict(meta_atlas_rows=full,source_dataset="Polioudakis2019",source_rows=len(part),unique_exact_original_barcodes=len(seen),
            matched_fraction=len(seen)/len(ids),matching_donors=donors,donors=group(matched,"Donor"),original_clusters=group(matched,"Cluster"),
            exactly_matching_umi_totals=sum(x==y for x,y in counts),median_secondary_to_original_umi_ratio=statistics.median(y/x for x,y in counts)),
        original_cluster_workbook=workbook(root/"original-clusters.xlsx"),
        published_fetal_results=dict(all_datasets=len(fetal),polioudakis=len(target),factor_counts=group(target,"factor"),
            cell_types=sorted({r["cell_type"] for r in target})),
        full_primary_count_matrix_recovered=False,condition="Original complete counts or cell-class means unavailable in the verified public sources",
        secondary_matrix_bytes=4590901794,secondary_matrix_downloaded=False,additional_gene_property_fits=0,
        public_reference_receipt="FETAL-REFERENCES.json")
    with args.out.open("x") as f: json.dump(data,f,indent=2,allow_nan=False);f.write("\n")


if __name__=="__main__":
    main()
