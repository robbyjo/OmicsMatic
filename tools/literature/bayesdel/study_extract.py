"""Extract only analysis-required public participant-derived fields on the private research host."""
import argparse,csv,json,zipfile
import xml.etree.ElementTree as E
from pathlib import Path
NS="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
def sheet(book,index):
    with zipfile.ZipFile(book) as z:
        ss=["".join(n.itertext()) for n in E.fromstring(z.read("xl/sharedStrings.xml"))]
        with z.open("xl/worksheets/sheet%d.xml"%index) as h:
            for _,row in E.iterparse(h,events=("end",)):
                if row.tag!=NS+"row":continue
                out={}
                for cell in row:
                    val=cell.findtext(NS+"v")
                    if val is not None:out[cell.get("r").rstrip("0123456789")]=ss[int(val)] if cell.get("t")=="s" else val
                row.clear()
                if out:yield out
def tsv(path,columns,rows):
    with path.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=columns,delimiter="\t",lineterminator="\n")
        w.writeheader();w.writerows(rows)
def extract(root):
    p=root/"P174";s=sheet(p/"mmc2.xlsx",3);head=next(s)
    cols=["chr","pos","ref","alt","hg19_chr","hg19_pos"]+[v for v in head.values() if v.startswith("BayesDel")]
    assert len(cols)==12
    data=[{v:r.get(k,".") for k,v in head.items() if v in cols} for r in s]
    assert len(data)==11
    tsv(p/"S5-bayesdel.tsv",cols,data)
    q=root/"P103";book=next(q.glob("*.xlsx"));s=sheet(book,6);next(s);hdr=next(s)
    fields=["cohort","subject_id","chrom","pos","ref","alt","gene","protein","mutant","ap_test_set","BayesDel_noAF"]
    k={v:c for c,v in hdr.items() if v in fields};assert set(k)==set(fields)
    v={};n=0
    with (q/"S5-private.tsv").open("w",newline="") as out:
        w=csv.DictWriter(out,fieldnames=fields,delimiter="\t",lineterminator="\n");w.writeheader()
        for r in s:
            row={v:r.get(k[v],"") for v in fields};w.writerow(row);n+=1
            key=(row["chrom"],row["pos"],row["ref"],row["alt"])
            v.setdefault(key,set()).add(row["BayesDel_noAF"])
    keys=["chrom","pos","ref","alt","scores"]
    tsv(q/"S5-distinct-alleles.tsv",keys,[dict(zip(keys,(*a,";".join(sorted(b))))) for a,b in v.items()])
    for i,name in [(2,"S1"),(5,"S4")]:
        rows=list(sheet(book,i));columns=list(dict.fromkeys(k for r in rows for k in r))
        tsv(q/(name+"-published.tsv"),columns,rows)
    return dict(P103_rows=n,P103_distinct_keys=len(v),P174_rows=len(data))
if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("root",type=Path);a=ap.parse_args();print(json.dumps(extract(a.root)))
