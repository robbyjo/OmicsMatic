"""Reconstruct the P014 site-by-metabolite matrices and compare with all released ANOVA and rank tests."""
import argparse,collections,csv,hashlib,json,re,statistics,zipfile
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
import pandas as pd
from scipy import stats

def read_tables(file):
    ns="{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
    with zipfile.ZipFile(file) as z:
        ss=["".join(x.itertext()) for x in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        def sheet(n):
            rr=ET.fromstring(z.read("xl/worksheets/sheet%d.xml"%n)).find(ns+"sheetData")
            return [{c.get("r").rstrip("0123456789"):(ss[int(c.findtext(ns+"v"))] if c.get("t")=="s" else c.findtext(ns+"v")) for c in r} for r in rr][2:]
        return [sheet(n) for n in [1,2,3]]
def make(file,out):
    (raw,anova,kw)=read_tables(file)
    source=pd.DataFrame(raw);source["J"]=pd.to_numeric(source["J"],errors="coerce")
    a={r["A"]:(float(r["B"]),float(r["C"])) for r in anova if r.get("A")}
    k={r["A"]:(float(r["B"]),float(r["C"])) for r in kw if r.get("A")};assert set(a)==set(k)
    roles=source[["L","M"]].drop_duplicates().set_index("L")["M"];assert len(roles)==len(set(roles.index))
    candidates=[];matrices={}
    for agg in ["mean","sum","max","first"]:
        wide=source.pivot_table(index="L",columns="F",values="J",aggfunc=agg).fillna(0)
        ranked=wide.var(axis=0).sort_values(ascending=False)
        tests={}
        for name in a:
            x=wide[name];groups=[x[roles.loc[x.index]==cat] for cat in sorted(roles.unique())]
            f,p=stats.f_oneway(*groups);h,q=stats.kruskal(*groups)
            tests[name]=[f,p,h,q]
        fa=sum(np.isclose(x[0],a[n][0],rtol=1e-6,atol=1e-9) for n,x in tests.items())
        kh=sum(np.isclose(x[2],k[n][0],rtol=1e-6,atol=1e-9) for n,x in tests.items())
        candidates.append(dict(duplicate_aggregation=agg,top_100_overlap=len(set(ranked.index[:100])&set(a)),published_F_matches=int(fa),published_H_matches=int(kh)))
        matrices[agg]=(wide,ranked,tests)
    best=max(candidates,key=lambda x:(x["published_F_matches"]+x["published_H_matches"],x["top_100_overlap"]))
    wide,ranked,tests=matrices[best["duplicate_aggregation"]];top=ranked.index[:100]
    X=wide[top].copy();Z=(X-X.mean(axis=0))/X.std(axis=0,ddof=0)
    U,s,V=np.linalg.svd(Z,full_matrices=False)
    # Match scikit-learn's historical full-SVD sign convention used in PCA.
    for j in range(U.shape[1]):
        sign=np.sign(U[np.abs(U[:,j]).argmax(),j]);U[:,j]*=sign;V[j,:]*=sign
    pc=U[:,:2]*s[:2]
    df=pd.DataFrame(dict(sample=wide.index,group=roles.reindex(wide.index).values,PC1=pc[:,0],PC2=pc[:,1]))
    df.to_csv(out/"P014-pca.tsv",sep="\t",index=False)
    X.index.name="sample";X.to_csv(out/"P014-top100.tsv",sep="\t");Z.index.name="sample";Z.to_csv(out/"P014-top100-scaled.tsv",sep="\t");Z.iloc[:,:25].to_csv(out/"P014-top25-scaled.tsv",sep="\t")
    with (out/"P014-statistics.tsv").open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(["metabolite","F","published_F","P_ANOVA","published_P_ANOVA","H","published_H","P_KW","published_P_KW"])
        for n,(F,p,H,q) in tests.items():w.writerow([n,F,a[n][0],p,a[n][1],H,k[n][0],q,k[n][1]])
    receipt=dict(workbook=file.name,sha256=hashlib.sha256(file.read_bytes()).hexdigest(),raw_rows=len(source),used_nonmissing_name_and_area=int(source[["F","J"]].dropna().shape[0]),
                 samples=len(wide),metabolites=len(wide.columns),groups=collections.Counter(df.group),candidate_aggregations=candidates,selected=best,
                 explained_PC1_PC2=(s[:2]**2/s.dot(s)).tolist(),pca_extremes={axis:list(df.iloc[[df[axis].argmin(),df[axis].argmax()]]["sample"]) for axis in ["PC1","PC2"]})
    (out/"P014-data.json").write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("workbook",type=Path);p.add_argument("out",type=Path);a=p.parse_args();make(a.workbook,a.out)
