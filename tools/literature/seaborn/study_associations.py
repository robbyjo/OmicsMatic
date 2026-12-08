"""Check P072 genome-wide QQ coordinates and P250 figure source data."""
import argparse,hashlib,json,math,posixpath,zipfile
from pathlib import Path
import xml.etree.ElementTree as E
import numpy as np
import pandas as pd
from scipy.stats import chi2
N="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
R="{http://schemas.openxmlformats.org/officeDocument/2006/relationships}id"
def digest(path,algorithm="sha256"):
    h=hashlib.new(algorithm)
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()
def sheets(path):
    with zipfile.ZipFile(path) as z:
        ss=["".join(x.itertext()) for x in E.fromstring(z.read("xl/sharedStrings.xml"))] if "xl/sharedStrings.xml" in z.namelist() else []
        wb=E.fromstring(z.read("xl/workbook.xml"))
        rel={t.get("Id"):t.get("Target") for t in E.fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        for sh in wb.find(N+"sheets"):
            t=rel[sh.get(R)];target=t.lstrip("/") if t.startswith("/") else posixpath.normpath(posixpath.join("xl",t))
            data=E.fromstring(z.read(target)).find(N+"sheetData")
            rows=[]
            for row in data:
                d={}
                for c in row:
                    key=c.get("r").rstrip("0123456789");v=c.findtext(N+"v")
                    if v is not None:d[key]=ss[int(v)] if c.get("t")=="s" else v
                if d:rows.append(d)
            yield sh.get("name"),rows
def p072(folder):
    f=folder/"GCST90275127.tsv";assert digest(f,"md5")=="870129a9bf87cbd2e5ff639c1ea51281"
    cols=["p_value","p_value_fe","p_value_mrmega","p_value_anc-het","p_value_res-het"]
    d=pd.read_csv(f,sep="\t",usecols=cols,na_values=["NA"],dtype="float64")
    summary={};coords=[]
    for col in cols:
        v=d[col].to_numpy();good=np.isfinite(v)&(v>0)&(v<=1)
        p=np.sort(v[good]);n=len(p)
        ii=np.unique(np.r_[np.arange(1,101),np.rint(np.geomspace(1,n,3000)).astype(int)])
        for i in ii:coords.append(dict(method=col,rank=int(i),total=n,expected=-math.log10((i-.5)/n),observed=-math.log10(p[i-1])))
        summary[col]=dict(valid=n,missing=int(np.isnan(v).sum()),zero=int(np.sum(v==0)),outside=int(np.sum((v<0)|(v>1))),
            median_p=float(np.median(p)),minimum_p=float(p[0]),lambda_1df=float(chi2.isf(np.median(p),1)/chi2.ppf(.5,1)),
            p_below_5e_8=int((p<5e-8).sum()),rendered_ranks=len(ii))
    pd.DataFrame(coords).to_csv(folder/"P072-genomewide-qq.tsv",sep="\t",index=False)
    table=next(s for n,s in sheets(next(folder.glob("*.xlsx"))) if n.startswith("Supplementary Table 1 -"))
    s1={r.get("A"):r for r in table};results=[]
    for k,label in s1["Cohort Population"].items():
        if k=="A":continue
        no=float(s1["Cases (including proxy)"][k]);nc=float(s1["Controls"][k])
        lam,reported=map(float,s1["λ / λ1000"][k].split("/"))
        results.append(dict(cohort=label,cases_including_proxy=no,controls=nc,published_lambda=lam,published_lambda_1000=reported,recomputed_from_rounded_lambda=1+(lam-1)*(1/no+1/nc)*500))
    result=dict(accession="GCST90275127",source_sha256=digest(f),source_md5=digest(f,"md5"),source_bytes=f.stat().st_size,association_rows=len(d),columns=summary,published_S1=results,
       method="(rank-0.5)/n and observed p on negative log10 scale, separately for finite 0<p<=1 in each column. Original full-cohort QQ positions unspecified. The 1-df median-P index does not establish MR-MEGA or heterogeneity degrees of freedom.")
    (folder/"gwas-figure.json").write_text(json.dumps(result,indent=2)+"\n")

def p250(folder):
    figures={}
    for f in sorted(folder.glob("*.xlsx")):
        info=[]
        for name,rows in sheets(f):
            head=rows[0];data=[r for r in rows[1:] if any(r.values())]
            item=dict(sheet=name,rows=len(data),numeric_or_label_columns=len(head))
            if name=="5a":
                prev=np.asarray([float(r["F"]) for r in data]);aft=np.asarray([float(r["G"]) for r in data])
                item.update(larger_milton_minus_original=int(np.sum(aft>prev)),tie=int(np.sum(aft==prev)),smaller_milton_minus_original=int(np.sum(aft<prev)))
                pd.DataFrame(dict(original=prev,augmented=aft)).to_csv(folder/"P250-fig5a.tsv",sep="\t",index=False)
            info.append(item)
        figures[f.name]=dict(sha256=digest(f),sheets=info)
    result=dict(source_workbooks=figures,total_workbooks=len(figures),total_figure_tabs=sum(len(x["sheets"]) for x in figures.values()),
        note="The deposited MILTON implementation does not identify the plotting library used for the individual figure panels.")
    (folder/"milton-figures.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);a=p.parse_args()
    p250(a.root/"P250");p072(a.root/"P072")
