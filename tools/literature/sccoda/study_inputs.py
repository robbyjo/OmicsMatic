"""Recover replicate-level public cell composition counts for P046 and P225 and cross-check independent source tables."""
import argparse
from collections import Counter
import csv
import hashlib
import io
import json
from pathlib import Path
import re
import urllib.request
import xml.etree.ElementTree as ET
import zipfile

P046_ZIP = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13668669.1/41586_2026_10987_MOESM4_ESM.zip"
P046_MEMBER = "2025-05-12504B-s4/Table7.xlsx"
P046_PROGRAM = ("https://raw.githubusercontent.com/enrach21/3D-Epigenome-of-Glial-Cell-Types-in-Developing-Human-Cortex-Scripts/"
                "353b9a93ec420b20c7cf2e2f3949e36759a3af04/Fig3/scRNA-seq/scCODA.py")
P225_XML = "https://pmc-oa-opendata.s3.amazonaws.com/PMC11339625.1/PMC11339625.1.xml"
ORIGINAL_HASHES = {"Table7.xlsx":"62920ea48214d61c5a4ab3b5da898b14bda2f69b2b68c71507f259cc15f89def",
                   "p225.xml":"7725a5b4e9d5208e9b28ee5989d69a28d3431be850442d64f216c47bc1b1f720",
                   "P046-scCODA.py":"edc4551be45132c9bdeb1b725ef0545894c1fb070e9ae1397a87c7cb08d5b6bc"}


def recover(folder):
    folder.mkdir(exist_ok=True)
    for name, url in [("p225.xml",P225_XML),("Table7.xlsx",P046_ZIP),("P046-scCODA.py",P046_PROGRAM)]:
        path=folder/name
        if not path.exists():
            with urllib.request.urlopen(url,timeout=100) as f:
                data=f.read()
            if name=="Table7.xlsx":
                with zipfile.ZipFile(io.BytesIO(data)) as z:
                    data=z.read(P046_MEMBER)
            if hashlib.sha256(data).hexdigest()!=ORIGINAL_HASHES[name]:
                raise ValueError("Source changed: "+name)
            path.write_bytes(data)
        if hashlib.sha256(path.read_bytes()).hexdigest()!=ORIGINAL_HASHES[name]:
            raise ValueError("Incorrect retained source: "+name)


def tsv(path, columns, rows):
    with path.open("x",newline="",encoding="utf-8") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(columns)
        w.writerows(rows)


def output_case(root, name, cats, samples):
    folder=root/name
    folder.mkdir()
    tsv(folder/"counts.tsv",["sample_id",*cats],[(s,*values) for s,_,values in samples])
    tsv(folder/"covariates.tsv",["sample_id","Condition"],[(s,group) for s,group,_ in samples])


def sheet_rows(z, strings, ix):
    with z.open(f"xl/worksheets/sheet{ix}.xml") as f:
        for _,node in ET.iterparse(f):
            if node.tag.endswith("}row"):
                values={}
                for cell in node:
                    v=cell.find("{*}v")
                    if v is not None:
                        col=re.fullmatch(r"([A-Z]+)[0-9]+",cell.attrib["r"]).group(1)
                        values[col]=strings[int(v.text)] if cell.get("t")=="s" else v.text
                yield values
                node.clear()


def p046(folder, root):
    with zipfile.ZipFile(folder/"Table7.xlsx") as z:
        strings=["".join(t.text or "" for t in si.findall(".//{*}t")) for si in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        lib=list(sheet_rows(z,strings,2))
        table=list(sheet_rows(z,strings,5))
        names=[table[2][c] for c in "BCDEFGHI"]
        if table[2]["A"]!="Replicate" or table[2]["J"]!="Total" or len(set(names))!=8:
            raise ValueError("Unexpected Tab7_5 columns")
        cells=sheet_rows(z,strings,3)
        next(cells); next(cells)
        headers=next(cells)
        if [headers[k] for k in ("A","B","I","M")]!=["Barcode","Replicate","Condition","class"]:
            raise ValueError("Unexpected Tab7_3 columns")
        detailed=Counter()
        sample_groups={}
        identifiers=set()
        flat=[]
        for row in cells:
            b,s,g,t=[row[k] for k in ("A","B","I","M")]
            if (s,b) in identifiers:
                raise ValueError("Duplicate compound cell identifier")
            identifiers.add((s,b))
            if g!=s.rsplit("_",1)[0] or sample_groups.setdefault(s,g)!=g or t not in names:
                raise ValueError("Inconsistent cell annotation")
            detailed[s,t]+=1
            flat.append((s,t,g))
    tsv(root/"P046-cells.tsv",["Replicate","class","Condition"],flat)
    samples=[]
    if lib[2]["C"]!="Sample name" or "removal of low quality clusters" not in lib[2]["J"]:
        raise ValueError("Unexpected library-QC header")
    qc={r["C"]:int(r["J"]) for r in lib[3:]}
    for row in table[3:]:
        s=row["A"];g=sample_groups[s]
        data=[int(row[k]) for k in "BCDEFGHI"]
        if data!=[detailed[s,c] for c in names] or not sum(data)==int(row["J"])==qc[s]:
            raise ValueError("Published per-cell, count or post-QC tables disagree")
        samples.append((s,g,data))
    grouped=Counter(g for _,g,_ in samples)
    if grouped!={"Ctrl":4,"sh4":4,"sh7":4} or len(flat)!=sum(sum(v) for _,_,v in samples):
        raise ValueError("Replicate or overall counts disagree")
    output_case(root,"P046-all",names,samples)
    for target in ["sh4","sh7"]:
        output_case(root,"P046-"+target,names,[row for row in samples if row[1] in ["Ctrl",target]])
    return {"source_url":P046_ZIP,"workbook_member":P046_MEMBER,"workbook_sha256":ORIGINAL_HASHES["Table7.xlsx"],
            "study_program":P046_PROGRAM,"study_program_sha256":ORIGINAL_HASHES["P046-scCODA.py"],
            "input":"Tab7_5 rows 4–15, B:I. Replicate labels in A and row totals in J.",
            "cell_validation":"Tab7_3 rows 4–29382, B (Replicate), I (Condition), M (class); compound replicate–barcode keys checked for uniqueness.",
            "sample_qc_validation":"Tab7_2 rows 4–15, C (Sample name) and J (post-filter cells)",
            "replicate_count":len(samples),"cell_type_count":len(names),"sample_by_type_entries_checked":len(names)*len(samples),
            "barcodes":len(flat),"replicates_by_condition":dict(grouped),"cell_types_in_published_order":names,
            "structural_zeros_in_published_count_table":sum(v==0 for _,_,x in samples for v in x),"post_qc_sample_totals_agree":True}


def p225(folder,root):
    doc=ET.parse(folder/"p225.xml")
    tables=[[[ "".join(c.itertext()).strip() for c in tr] for tr in t.findall(".//tr")] for t in doc.iter("table-wrap")]
    demos,group_totals,donor_counts=tables
    if demos[0][:2]!=["ID","Condition"] or group_totals[0][1:]!=["dup15q/CNV","ASD","Control","Total"]:
        raise ValueError("Unexpected P225 published tables")
    num=lambda text:int(text.replace(",",""))
    groups={r[0]:r[1] for r in demos[1:]}
    cats=donor_counts[0][1:]
    samples=[]; verified=Counter(); unique=set(); prefixes=0
    for i,row in enumerate(donor_counts[1:-1]):
        source_id=row[0]
        key=source_id if source_id in groups else source_id.removeprefix("ABN_")
        if key not in groups or key in unique:
            raise ValueError("Ambiguous donor link between published Tables 1 and 3")
        unique.add(key);prefixes+=int(key!=source_id)
        group=groups[key]
        values=[num(v) for v in row[1:]]
        samples.append((f"sample-{i+1:02d}",group,values))
        for cat,v in zip(cats,values):
            verified[group,cat]+=v
    if len(unique)!=20 or unique!=set(groups) or prefixes!=4 or len(cats)!=17:
        raise ValueError("Unexpected cohort or cell categories")
    ordered_groups=["dup15q","ASD","control"]
    for row in group_totals[1:-1]:
        cat="T cell" if row[0]=="T-cells" else row[0]
        numbers=[verified[g,cat] for g in ordered_groups]
        if cat not in cats or [*numbers,sum(numbers)]!=list(map(num,row[1:])):
            raise ValueError("Reconstructed count disagrees with published condition margins")
    sums=[sum(v[i] for _,_,v in samples) for i in range(len(cats))]
    group_sums=[sum(sum(v) for _,h,v in samples if h==g) for g in ordered_groups]
    if sums!=list(map(num,donor_counts[-1][1:])) or [*group_sums,sum(sums)]!=list(map(num,group_totals[-1][1:])):
        raise ValueError("Reconstructed count totals disagree")
    output_case(root,"P225-all",cats,samples)
    return {"source_url":P225_XML,"source_sha256":ORIGINAL_HASHES["p225.xml"],"counts":"Table 3","group_membership":"Table 1",
            "independent_margin":"Table 2; 51 condition-by-cell-type counts, 17 cell-type totals and all condition totals agree.",
            "donors":len(samples),"cell_types_in_published_order":cats,"cell_types":len(cats),"nuclei":sum(sums),
            "condition_donor_totals":dict(Counter(g for _,g,_ in samples)),
            "condition_nucleus_totals":dict(zip(ordered_groups,group_sums)),
            "donor_join":"16 literal matches. Four remaining Table 3 labels match Table 1 after removing literal ABN_ prefix. All 20 matches unique.",
            "column_join":"Table 2 T-cells corresponds to Table 3 T cell. No column omitted.",
            "structural_zeros_in_published_count_table":sum(v==0 for _,_,x in samples for v in x)}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("originals",type=Path)
    p.add_argument("new_private_output",type=Path)
    p.add_argument("public_source_summary",type=Path)
    a=p.parse_args()
    recover(a.originals); a.new_private_output.mkdir(mode=0o700)
    summary={"P046":p046(a.originals,a.new_private_output),"P225":p225(a.originals,a.new_private_output)}
    a.public_source_summary.write_text(json.dumps(summary,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
