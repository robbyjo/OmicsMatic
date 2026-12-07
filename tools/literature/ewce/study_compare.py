"""Compare every sampled original/Java sum and replay the P035 correction families from the raw EWCE tests."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import numpy as np
from study_packaged import DISPLAY,PRIMARY

KEYS=["stage","dataset","region","cell_class","cell_type","factor"]
LABELS={"adult_F2":"SB","adult_F4":"Int","adult_Hier":"P-factor","adult_F2_Q":"Q-SNP-SB","adult_F4_Q":"Q-SNP-Int"}


def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def bh(values):
    vals=np.array(values,dtype=float)
    idx=np.argsort(vals,kind="stable")
    result=np.empty(len(vals))
    ranked=vals[idx]*len(vals)/np.arange(1,len(vals)+1)
    result[idx]=np.minimum(1.0,np.minimum.accumulate(ranked[::-1])[::-1])
    return result


def bootstrap_matrix(path):
    with (gzip.open if path.suffix==".gz" else open)(path,"rt") as f:
        header=f.readline().rstrip().split("\t")
        mat=np.loadtxt(f,delimiter="\t")
    if not np.array_equal(mat[:,0],np.arange(1,len(mat)+1)):raise ValueError("Replicate order: "+str(path))
    return header[1:],mat[:,1:]


def compare(case,op,nprefix):
    obs=read(op/"observed.tsv"); source=read(op/"results.tsv");java=read(nprefix/"results.tsv")
    native_by={r["CellType"]:r for r in java}
    meta=json.loads((op/"run.json").read_bytes())
    ro,rb=bootstrap_matrix(op/"bootstrap-sums.tsv.gz");jo,jb=bootstrap_matrix(nprefix/"bootstrap-sums.tsv")
    if ro!=jo or len(source)!=len(java) or set(ro)!=set(native_by) or rb.shape!=jb.shape or rb.shape!=(100000,10):
        raise ValueError("Model or sample dimensions differ: "+case)
    if not np.allclose(rb,jb,rtol=4e-15,atol=2e-13):raise ValueError("Paired bootstrap sums differ: "+case+" "+str(np.max(np.abs(rb-jb))))
    max_delta={};recomputed=[];expanded=[]
    for i,cell in enumerate(ro):
        expected=next(r for r in source if r["CellType"]==cell)
        hit=float(next(r["hit_sum"] for r in obs if r["CellType"]==cell))
        draws=rb[:,i];p=float(np.count_nonzero(draws>=hit)/len(draws))
        if p!=float(expected["p"]):raise ValueError("Raw upper-tail count mismatch: "+cell)
        mean=float(np.mean(draws));sd=float(np.std(draws,ddof=1))
        if not math.isclose(hit/mean,float(expected["fold_change"]),rel_tol=1e-13) or not math.isclose((hit-mean)/sd,float(expected["sd_from_mean"]),rel_tol=1e-12,abs_tol=1e-12):
            raise ValueError("Fold change or sd mismatch: "+cell)
        for column in ("p","q","fold_change","sd_from_mean"):
            left=float(expected[column]);right=float(native_by[cell][column])
            max_delta[column]=max(max_delta.get(column,0),abs(left-right))
            if not math.isclose(left,right,rel_tol=2e-12,abs_tol=3e-13):raise ValueError("EWCE result differs: "+case+" "+column)
        lower=np.count_nonzero(draws<=hit)/len(draws)
        expanded.append(dict(case=case,cell_type=cell.replace("_"," "),p=p,p_lower_tail=float(lower),fold_change=float(expected["fold_change"]),sd_from_mean=float(expected["sd_from_mean"]),within_list_fdr=float(expected["q"]),permutation_exceedances=int(np.count_nonzero(draws>=hit)),
                             permutation_mcse=float(math.sqrt(p*(1-p)/len(draws)))))
        recomputed.append(p)
    expected_q=bh(recomputed)
    for i,row in enumerate(expanded):
        if not math.isclose(row['within_list_fdr'],expected_q[i],abs_tol=1e-15):raise ValueError("Within list BH mismatch")
    return dict(case=case,replicates=meta["reps"],seed=meta["seed"],requested=meta["requested"],matched=meta["used"],background=meta["background"],cell_types=len(ro),
                numeric_sums=rb.size,binary64_exact_sums=int(np.count_nonzero(rb==jb)),max_abs_bootstrap_sum=float(np.max(np.abs(rb-jb))),
                max_abs_result_delta=max_delta,original_elapsed_seconds=meta["elapsed_seconds"]),expanded


def family(name,case_names,rows,source,paper,work,jar):
    folder=work/name;folder.mkdir(parents=True,exist_ok=True);selected=[]
    for case,pretty in case_names:
        for row in rows[(source,case)]:
            cell=row["cell_type"];orig=paper.get((pretty,cell))
            template=next(r for (f,lab),r in paper.items() if lab==cell)
            r={k:template[k] for k in KEYS};r["factor"]=pretty
            selected.append((r,row,orig))
    raw=folder/"p.tsv"
    with raw.open("w",newline="") as dst:
        writer=csv.DictWriter(dst,fieldnames=[*KEYS,"p"],delimiter="\t",lineterminator="\n");writer.writeheader()
        for key,row,_ in selected:writer.writerow({**key,"p":row["p"]})
    native=folder/"java"
    cmd=["java","-jar",str(jar),"ewce","adjust-study","--input",str(raw),"--out",str(native)]
    subprocess.run(cmd,check=True,stdout=subprocess.DEVNULL)
    adjusted={tuple(r[k] for k in KEYS):float(r["fdr"]) for r in read(native/"adjusted.tsv")}
    if len(adjusted)!=len(selected):raise ValueError("Incomplete family")
    q=bh([r["p"] for _,r,_ in selected]);out=[];calls=[0,0,0,0]
    for i,(key,row,original) in enumerate(selected):
        expected=float(q[i]);value=adjusted[tuple(key[k] for k in KEYS)]
        if not math.isclose(expected,value,abs_tol=1e-15):raise ValueError("Study BH mismatch")
        if original:
            pub=float(original["fdr"]);calls[int(pub<.05)*2+int(expected<.05)]+=1
        else:pub="NA"
        out.append(dict(multiple_testing_family=name,background=source,case=row["case"],**key,p=row["p"],fold_change=row["fold_change"],
                        sd_from_mean=row["sd_from_mean"],within_list_fdr=row["within_list_fdr"],study_family_fdr=expected,published_ewce_fdr=pub,
                        permutation_exceedances=row["permutation_exceedances"],permutation_mcse=row["permutation_mcse"],p_lower_tail=row["p_lower_tail"]))
    return dict(name=name,tests=len(selected),published_compared=sum(calls),both_below_0_05=calls[3],published_only=calls[2],rerun_only=calls[1],both_at_or_above_0_05=calls[0],
                original_raw_p_to_independent_and_native_BH_verified=True),out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","paper","original","default","java","work","out","table"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();a.work.mkdir(parents=True,exist_ok=True);data={};checks=[]
    for source,base,names in (("expressed",a.original,PRIMARY),("homologene",a.default,DISPLAY)):
        for n in names:
            check,data[source,n]=compare(n, base/n,a.java/source/n);checks.append(dict(background_choice=source,**check))
    paper={(r["factor"],r["cell_type"]):r for r in read(a.paper) if r["dataset"]=="Siletti et al." and r["region"]=="NonNeuronal"}
    usual=[(n,LABELS[n]) for n in DISPLAY];plus=usual+[(n,LABELS[n]) for n in ("adult_F2_Q","adult_F4_Q")]
    cases=[("displayed_3_factors","expressed",usual),("displayed_plus_2_Q","expressed",plus),("default_homologene_3","homologene",usual),
        ("ensembl_date_sensitivity_3","expressed",[(n if n!="adult_F4" else "adult_F4_ensembl_date_sensitivity",l) for n,l in usual]),
        ("minus_hier_sensitivity_3","expressed",[(n+"_minus_Hier_sensitivity" if n!="adult_Hier" else n,l) for n,l in usual])]
    records=[];families=[]
    for label,b,names in cases:
        f,r=family(label,names,data,b,paper,a.work,a.jar);records.extend(r);families.append(f)
    with a.table.open("w",newline="") as dest:
        writer=csv.DictWriter(dest,fieldnames=list(records[0]),delimiter="\t",lineterminator="\n");writer.writeheader();writer.writerows(records)
    result=dict(status="PASS",rng="R Mersenne-Twister/Rejection; seed 1 reset for each independent list run",
        native_jar_sha256=hashlib.sha256(a.jar.read_bytes()).hexdigest(),runs=checks,original_permutations=sum(r["replicates"] for r in checks),
        original_vs_java_cell_specific_sums=sum(r["numeric_sums"] for r in checks),families=families,table_sha256=hashlib.sha256(a.table.read_bytes()).hexdigest())
    a.out.write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main()
