"""Align released P046 metadata to the MEX cell axis; extract published class results."""
import argparse, csv, hashlib, json, re
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"

def rows(book, sheet):
    with ZipFile(book) as z:
        ss=["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        with z.open("xl/worksheets/sheet"+str(sheet)+".xml") as fp:
            for _,row in ET.iterparse(fp,events=("end",)):
                if row.tag!=NS+"row": continue
                cells={}
                for c in row.findall(NS+"c"):
                    value=c.findtext(NS+"v")
                    if value is not None:
                        cells[re.match("[A-Z]+",c.get("r"))[0]]=ss[int(value)] if c.get("t")=="s" else value
                i=int(row.get("r"))
                if i==3: header=cells
                elif i>3 and cells: yield {label:cells.get(k,"") for k,label in header.items()}
                row.clear()

def write(path,header,data):
    with path.open("x",newline="") as f:
        out=csv.DictWriter(f,fieldnames=header,delimiter="\t",lineterminator="\n",extrasaction="ignore")
        out.writeheader()
        out.writerows(data)

def audit(root):
    book=root/"Table7.xlsx"; wh=hashlib.sha256(book.read_bytes()).hexdigest()
    assert wh=="62920ea48214d61c5a4ab3b5da898b14bda2f69b2b68c71507f259cc15f89def"
    pubs=list(rows(book,4))
    assert len(pubs)==16 and len({(r["Cell_Type"],r["Knock_Down"]) for r in pubs})==16
    write(root/"source-results.tsv",list(pubs[0]),pubs)
    meta=list(rows(book,3));lookup={r["Barcode"]:r for r in meta}
    ids=(root/"LHX2/barcodes.tsv").read_text().splitlines()
    assert len(lookup)==len(meta)==len(ids)==len(set(ids))==29379 and set(ids)==lookup.keys()
    write(root/"metadata-private.tsv",["Barcode","Replicate","nCount_RNA","nFeature_RNA","percent.mt","Condition","class"],[lookup[k] for k in ids])
    with (root/"LHX2/matrix.mtx").open() as f:
        assert f.readline().strip()=="%%MatrixMarket matrix coordinate integer general"
        n,m,nz=map(int,f.readline().split())
    assert n==len((root/"LHX2/features.tsv").read_text().splitlines())==36602 and m==29379 and nz==159158885
    groups={(r["Condition"],r["Replicate"]) for r in meta}
    assert all(s[-1] in "1234" for _,s in groups)
    return dict(status="PASS",cells=m,features=n,nonzero=nz,matched_unique_barcodes=len(lookup),
                identical_workbook_and_matrix_order=[r["Barcode"] for r in meta]==ids,
                public_class_results=pubs,public_class_rows=len(pubs),
                class_counts=dict(sorted(Counter(r["class"] for r in meta).items())),
                condition_counts=dict(sorted(Counter(r["Condition"] for r in meta).items())),
                replicate_levels=len({r["Replicate"] for r in meta}),condition_replicate_labels=len(groups),
                batch_levels=len({r["Replicate"][-1] for r in meta}),workbook_sha256=wh,
                scope="Public supplemental metadata and source results. Individual barcodes remain in host-local files.")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--stage",type=Path,required=True)
    cli.add_argument("--out",type=Path,required=True)
    a=cli.parse_args();result=audit(a.stage)
    with a.out.open("x") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
