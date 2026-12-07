"""Compare printed S10 counts to source pixel OCR and independently released workbook totals."""
import argparse
from collections import Counter, defaultdict
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import subprocess
import xml.etree.ElementTree as ET
import zipfile
import numpy as np
from PIL import Image, ImageOps


def sheet(path, name):
    # Both publisher workbooks use standard shared-string OOXML cells.
    with zipfile.ZipFile(path) as archive:
        book = ET.fromstring(archive.read("xl/workbook.xml"))
        sheets = [s.get("name") for s in book.findall(".//{*}sheet")]
        table = ET.fromstring(archive.read("xl/worksheets/sheet%d.xml" % (sheets.index(name)+1)))
        strings = ["".join(node.itertext()) for node in ET.fromstring(archive.read("xl/sharedStrings.xml"))]
        out = []
        for row in table.findall(".//{*}row"):
            data = {}
            for cell in row.findall("{*}c"):
                v = cell.findtext("{*}v","")
                data[re.sub(r"[0-9]+$","",cell.get("r"))] = strings[int(v)] if v and cell.get("t")=="s" else v
            out.append(data)
        return out


def ocr(image, exe, psm, scale):
    image=image.resize((image.width*scale,image.height*scale),Image.Resampling.LANCZOS)
    payload=io.BytesIO()
    image.save(payload,"PNG")
    return subprocess.run([exe,"stdin","stdout","--psm",str(psm)],input=payload.getvalue(),check=True,capture_output=True).stdout.decode("utf8").strip()


def workbook(wgs, modern, counts):
    section={"Western Armenians":"WA","Eastern Armenians":"EA","Central Armenians":"CA"}
    f=Counter()
    for row in sheet(wgs,"WGS"):
        if row.get("A") in section: current=section[row["A"]]
        if row.get("E") not in ("M","F"): continue
        f["Sasun" if row["B"].casefold()=="sasun" else current]+=1
    expected=Counter({p:n for p,n in counts.items() if p in ("CA","EA","WA","Sasun")})
    assert f==expected and sum(f.values())==36
    m=sheet(modern,"Modern_data")
    sizes=defaultdict(list)
    for row in m[1:]:
        if row.get("B","").isdigit():sizes[row["A"]].append(int(row["B"]))
    overlap=counts.keys() & sizes.keys()
    return dict(WGS_region_counts=dict(sorted(f.items())),WGS_all_four_group_totals_match_figure=True,
                S2_exact_population_spelling_overlap=len(overlap),
                S2_overlap_with_at_least_one_source_row_of_exact_size=sum(counts[k] in sizes[k] for k in overlap),
                S2_overlap_with_total_across_listed_sources_equal_to_figure=sum(counts[k]==sum(sizes[k]) for k in overlap),
                S2_modern_has_an_explicit_fineSTRUCTURE_inclusion_column=any("finestructure" in name.casefold() for name in m[0].values()))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ["image","counts","wgs","modern","out"]:
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--tesseract",default="tesseract")
    a=p.parse_args()
    leaves=defaultdict(list)
    totals=Counter()
    with a.counts.open(encoding="utf8") as f:
        for r in csv.DictReader(f,delimiter="\t"):
            leaves[r["leaf"]].append(int(r["count"]))
            totals[r["population"]]+=int(r["count"])
    im=Image.open(a.image).convert("RGB")
    b=np.asarray(im).max(axis=2)<140
    axis=np.where(b[:,473])[0]
    ys=[round((g[0]+g[-1])/2) for g in np.split(axis,np.where(np.diff(axis)>1)[0]+1)]
    def numbers(s):
        return [int(v[0]) if v else 1 for v in [re.findall(r"[0-9]+",part) for part in s.split(";")]]
    lines=[line for line in ocr(im.crop((477,0,1162,2344)),a.tesseract,6,2).splitlines() if line.strip()]
    assert len(lines)==len(ys)==len(leaves)==86
    mismatches=[i for i,line in enumerate(lines) if numbers(line)!=leaves[str(i+1)]]
    recovered=[]
    for i in mismatches:
        y=ys[i]
        # First isolate the entire original label. If a count is read as a letter,
        # isolate the word between the original horizontal gaps and repeat at 5x.
        row=ocr(im.crop((477,y-12,1162,y+13)),a.tesseract,7,4)
        if numbers(row)==leaves[str(i+1)]:recovered.append(i+1);continue
        parts=lines[i].split(";")
        ix=np.flatnonzero(b[y-10:y+10,477:].any(axis=0))+477
        words=np.split(ix,np.where(np.diff(ix)>4)[0]+1)
        if len(parts)!=len(words):raise ValueError("Unresolved count in printed row %d"%(i+1))
        for n,word in enumerate(words):
            if numbers(parts[n])==[leaves[str(i+1)][n]]:continue
            crop=im.crop((int(word[0])-4,y-11,int(word[-1])+1,y+12))
            parts[n]=ocr(ImageOps.expand(crop,4,fill="white"),a.tesseract,8,5).rstrip(" ;")
        if numbers(";".join(parts))!=leaves[str(i+1)]:raise ValueError("Unresolved printed count at row %d"%(i+1))
        recovered.append(i+1)
    result=dict(status="PASS",input_sha256={k:sha256(getattr(a,k).read_bytes()).hexdigest() for k in ["image","counts","wgs","modern"]},
                terminal_rows=len(leaves),first_pass_count_vectors_exact=len(lines)-len(mismatches),
                cropped_rechecks_exact=recovered,all_terminal_count_vectors_exact=True,printed_individuals=sum(totals.values()),
                workbook=workbook(a.wgs,a.modern,totals))
    a.out.write_text(json.dumps(result,indent=2)+"\n",encoding="utf8",newline="\n")


if __name__=="__main__":
    main()
