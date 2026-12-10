"""Reproduce the P147 Figure 6 panels from the archived numeric lead-variant tables."""
import argparse,csv,json,math,re
import numpy as np
import pandas as pd
from scipy.stats import linregress

import hashlib,io,pickle,zipfile
from pathlib import Path
ARCHIVE=Path('ltpi_replicator-main.zip')
EXPECTED_MD5='1b4f15ad052a37f746a2f7d9b5f4a9f3'
class ReleasedFigureUnpickler(pickle.Unpickler):
    allowed={('pandas.core.frame','DataFrame'),('pandas.core.internals.managers','BlockManager'),
      ('pandas.core.indexes.base','_new_Index'),('pandas.core.indexes.base','Index'),
      ('numpy.core.multiarray','_reconstruct'),('numpy','ndarray'),('numpy','dtype'),('builtins','slice')}
    def find_class(self,module,name):
        if (module,name) not in self.allowed:raise pickle.UnpicklingError((module,name))
        return super().find_class(module,name)
def read_figure(archive):
    with archive.open('rb') as f:assert hashlib.file_digest(f,'md5').hexdigest()==EXPECTED_MD5
    with zipfile.ZipFile(archive) as z:
        b=z.read('ltpi_replicator-main/Figure6/data/Figure6_data.pkl')
    assert hashlib.sha256(b).hexdigest()=='f44c3abea7de7b14ad890393987c1b8151fa2e5d3b0fa3736e7713f31686e776'
    return ReleasedFigureUnpickler(io.BytesIO(b)).load()

def main(root,out):
    source=root/ARCHIVE
    full,specific,shared,method_a,method_b=read_figure(source)
    assert (method_a,method_b)==("LTPI","PHECODE")
    prefix="ltpi_replicator-main/Figure6/"
    with zipfile.ZipFile(source) as z:
        notebook=z.read(prefix+"Figure6.ipynb")
        assert hashlib.sha256(notebook).hexdigest()=="15806256dab448e0ef199ae0143987bf6850af60e33fe1232006a5bd06f0ce30"
        notes=json.loads(notebook)
        recorded=[x for cell in notes["cells"] for item in cell.get("outputs",[]) for x in item.get("text",[]) if x.startswith("SE of R^2")]
    assert len(recorded)==4
    rows=[]
    for method in ("PHECODE","LTPI"):
        for setname,table in (("common",full[method]),("specific",specific[method])):
            for ix,(variant,v) in enumerate(table.iterrows()):
                chrom=int(v.CHROM);pos=int(v.GENPOS);a=v.ALLELE0;b=v.ALLELE1
                assert f"{chrom}-{pos}-{a}-{b}"==variant
                rows.append(dict(method=method,set=setname,row=ix+1,variant=variant,chrom=chrom,pos=pos,a0=a,a1=b,
                    beta=float(v["BETA_"+method]),se=float(v["SE_"+method]),logp=float(v["LOG10P_"+method]),
                    replication_beta=float(v.BETA_replication),replication_se=float(v.SE_replication),
                    replication_logp=float(v.LOG10P_replication)))
    with (root/"figure6-leads.tsv").open("x") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n");w.writeheader();w.writerows(rows)
    numbers=[]
    for idx,(method,scope) in enumerate([("PHECODE","all"),("LTPI","all"),("PHECODE","specific"),("LTPI","specific")]):
        d=[r for r in rows if r["method"]==method and (scope=="all" or r["set"]==scope)]
        x=np.array([r["beta"] for r in d]);y=np.array([r["replication_beta"] for r in d])
        n=len(d);direct=linregress(x,y);xc=x-x.mean();yc=y-y.mean()
        independent=xc.dot(yc)/xc.dot(xc)
        assert math.isclose(direct.slope,independent,rel_tol=1e-12)
        rng=np.random.default_rng(147+idx)
        # Source notebook bootstraps the paired rows and computes SD(R squared) with ddof=1.
        # The present fixed-seed sensitivity reports both that estimand and SD(slope).
        indices=rng.integers(n,size=(1000,n));xs=x[indices];ys=y[indices]
        xs=xs-xs.mean(axis=1,keepdims=True);ys=ys-ys.mean(axis=1,keepdims=True)
        xy=np.sum(xs*ys,axis=1);xx=np.sum(xs**2,axis=1);yy=np.sum(ys**2,axis=1)
        slopes=xy/xx;rsq=xy**2/(xx*yy)
        numbers.append(dict(method=method,panel=scope,rows=n,unique_variant_ids=len({r["variant"] for r in d}),
            in_source_shared_id_list=sum(r["variant"] in shared for r in d),same_effect_sign=int(np.sum(np.sign(x)==np.sign(y))),
            slope=float(direct.slope),ols_slope_standard_error=float(direct.stderr),r_squared=float(direct.rvalue**2),
            source_notebook_saved_bootstrap_sd_r_squared=float(recorded[idx].split(":")[-1]),
            reseeded_sd_r_squared=float(rsq.std(ddof=1)),reseeded_sd_slope=float(slopes.std(ddof=1)),bootstrap_replicates=1000,
            sensitivity_seed=147+idx))
    assert [k["rows"] for k in numbers]==[175,444,38,280] and numbers[3]["same_effect_sign"]==275
    result=dict(status="MEASURED",doi="10.5281/zenodo.14531633",archive_md5=EXPECTED_MD5,
        panels=numbers,source_table_rows=len(rows),figure_input_sha256="f44c3abea7de7b14ad890393987c1b8151fa2e5d3b0fa3736e7713f31686e776",
        notebook_sha256="15806256dab448e0ef199ae0143987bf6850af60e33fe1232006a5bd06f0ce30",
        interpretation="The plotting script fits a slope with intercept and labels it with the bootstrap standard deviation of R-squared. The text calls the parenthetical quantity an s.e.m.; actual slope uncertainty is separately estimated. The archived table omits disease labels. Each table row is an allele-specific locus estimate, including recurrent positions.")
    with out.open("x") as f:json.dump(result,f,indent=2);f.write("\n")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--stage",type=Path,required=True);cli.add_argument("--out",type=Path,required=True)
    a=cli.parse_args();main(a.stage,a.out)
