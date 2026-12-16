"""Prepare the open GEO historical skin cohort, observed twin pedigree, and prespecified CpGs."""
import argparse, collections, csv, gzip, hashlib, json, re
from pathlib import Path
import numpy as np
from scipy.stats import norm, rankdata

NAMED = ("cg00001687","cg01543583","cg03923277","cg05215272","cg21460582","cg23904955")

def invnorm(x):
    # Average ranks and the (rank-0.5)/n convention used by GenABEL rntransform.
    mask=np.isfinite(x)
    y=np.full(len(x),np.nan)
    y[mask]=norm.ppf((rankdata(x[mask],method="average")-.5)/mask.sum())
    return y

def field(x):
    return "NA" if not np.isfinite(x) else "%.17g"%x

def prepare(source,stage):
    stage.mkdir(parents=True,exist_ok=True)
    work=stage/"inputs";work.mkdir(exist_ok=True)
    characteristics={}
    selected={}
    all_probes=set()
    absolute=[]
    complete=observations=rows=0
    with gzip.open(str(source),"rt") as f:
        for line in f:
            if line.startswith("!Sample_characteristics_ch1"):
                vals=next(csv.reader([line.rstrip()],delimiter="\t"))[1:]
                key,first=vals[0].split(": ",1)
                characteristics[key]=[v.split(": ",1)[1] for v in vals]
            if line.startswith("!series_matrix_table_begin"):break
        ids=next(csv.reader([next(f).rstrip()],delimiter="\t"))[1:]
        n=len(ids);assert n==len(set(ids))==322
        pedigree=characteristics["relatedness identification id"]
        families=collections.defaultdict(list)
        for i,k in enumerate(pedigree):families[k].append(i)
        assert all(len(v)<=2 for v in families.values())
        mz=[v for k,v in families.items() if len(v)==2 and k.startswith("monozygotic_")]
        dz=[v for k,v in families.items() if len(v)==2 and k.startswith("dizygotic_")]
        left_m,right_m=np.asarray(mz).T;left_d,right_d=np.asarray(dz).T
        K=np.eye(n)*.5
        for (a,b),phi in [(t,.5) for t in mz]+[(t,.25) for t in dz]:K[a,b]=K[b,a]=phi
        for name,mat in (("pedigree.tsv",K),("unrelated.tsv",.5*np.eye(n))):
            with (work/name).open("w") as output:
                wr=csv.writer(output,delimiter="\t",lineterminator="\n");wr.writerow(["id"]+ids)
                for i,x in enumerate(ids):wr.writerow([x]+["%g"%v for v in mat[i]])
        def block(plist,payload,index):
            nonlocal complete,observations
            values=np.fromstring(" ".join(payload).replace("null","nan").replace("NA","nan"),sep=" ").reshape(len(plist),n)
            assert np.isfinite(values).sum()==(np.isnan(values)==False).sum()
            finite=values[np.isfinite(values)]
            assert finite.min()>=0 and finite.max()<=1
            observations+=len(finite)
            valid=np.all(np.isfinite(values),axis=1);complete+=int(valid.sum())
            b=values[valid]
            if len(b):
                m=np.abs(b[:,left_m]-b[:,right_m]).mean(axis=1)
                d=np.abs(b[:,left_d]-b[:,right_d]).mean(axis=1)
                absolute.append(np.stack((m,d),axis=1))
            for i,k in enumerate(plist):
                if k in NAMED or (index+i)%50000==0:
                    selected[k]=(index+i,values[i].copy(),"article_text" if k in NAMED else "every_50000th_row")
        pl=[];data=[]
        for line in f:
            if line.startswith("!series_matrix_table_end"):break
            name,values=line.rstrip("\n").split("\t",1);name=name.strip('"')
            assert name not in all_probes;all_probes.add(name)
            pl.append(name);data.append(values)
            if len(pl)==1024:
                block(pl,data,rows);rows+=len(pl);pl=[];data=[]
        if pl:block(pl,data,rows);rows+=len(pl)
    ages=np.asarray(characteristics["age at biopsy"],float);bmi=np.asarray(characteristics["bmi"],float)
    bead=[v.split("_") for v in characteristics["beadchip and order on beadchip (sentrix id)"]]
    assert len(set(characteristics["gender"]))==1 and np.all(np.isfinite(ages)) and np.all(np.isfinite(bmi))
    traits={};audit={}
    for name,(idx,y,selection) in selected.items():
        yc=y.copy();removed=0
        for iteration in range(3):
            mask=np.isfinite(yc);dt=np.nanstd(yc,ddof=1);mu=np.nanmean(yc)
            bad=mask & (np.abs(yc-mu)>10*dt)
            removed+=int(bad.sum());yc[bad]=np.nan
        traits[name]=invnorm(yc)
        audit[name]={"selection":selection,"zero_based_row":idx,"finite":int(np.isfinite(y).sum()),"removed_outliers":removed,
                     "raw_mean":float(np.nanmean(y)),"raw_sd":float(np.nanstd(y,ddof=1))}
    with (work/"phenotypes.tsv").open("w") as output:
        wr=csv.writer(output,delimiter="\t",lineterminator="\n");wr.writerow(["id","age","bmi","chip","position"]+list(traits))
        for i,id_ in enumerate(ids):wr.writerow([id_,field(ages[i]),field(bmi[i]),bead[i][0],bead[i][1]]+[field(arr[i]) for arr in traits.values()])
    with (work/"raw-beta.tsv").open("w") as output:
        wr=csv.writer(output,delimiter="\t",lineterminator="\n");wr.writerow(["id"]+list(selected))
        for i,id_ in enumerate(ids):wr.writerow([id_]+[field(item[1][i]) for item in selected.values()])
    diffs=np.vstack(absolute)
    r={"geo":"GSE90124","paper":"10.1016/j.ajhg.2024.07.010","individuals":n,"array_rows":rows,
       "finite_beta_values":observations,"complete_array_rows":complete,"complete_mz_pairs":len(mz),"complete_dz_pairs":len(dz),
       "labelled_singletons":sum(k.startswith("singleton") for k in families),"unpaired_dz":sum(k.startswith("dizygotic") and len(v)==1 for k,v in families.items()),
       "age_range":[float(ages.min()),float(ages.max())],"bmi_range":[float(bmi.min()),float(bmi.max())],
       "chip_levels":len(set(b[0] for b in bead)),"position_levels":len(set(b[1] for b in bead)),
       "complete_rows_mean_abs_beta_difference":{"MZ":float(diffs[:,0].mean()),"DZ":float(diffs[:,1].mean()),
          "MZ_smaller_rows":int(np.sum(diffs[:,0]<diffs[:,1])),"equal_rows":int(np.sum(diffs[:,0]==diffs[:,1]))},
       "specified":list(NAMED),"missing_named":sorted(set(NAMED)-set(selected)),"selected":audit,
       "source_normalization":"GEO beta M/(M+U+100), after source probe QC; P219 used regRCPqn.","inverse_normal":"Average ranks, (r-0.5)/n; ties averaged; remove >10 SD three times before transforming, per P219."}
    (stage/"P219-SKIN-COHORT.json").write_text(json.dumps(r,indent=2)+"\n");print(json.dumps(r),flush=True)
if __name__=="__main__":
    q=argparse.ArgumentParser(description=__doc__);q.add_argument("source",type=Path);q.add_argument("stage",type=Path)
    a=q.parse_args();prepare(a.source,a.stage)
