"""Run MAGMA gene-property and marker-set sensitivity analyses for ten authentic Siletti superclusters."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import hashlib
import json
from pathlib import Path
import subprocess
import time

FACTORS=("F2","F4","P","F1","F3","F5")
FOCAL={"F2":"SB","F4":"Int","P":"P-factor"}


def bh(data):
    ordered=sorted(enumerate(data),key=lambda x:x[1],reverse=True)
    result=[0.0]*len(data);current=1.0
    for i,(index,p) in enumerate(ordered):
        current=min(current,len(data)/(len(data)-i)*p)
        result[index]=current
    return result


def analyse(a,factor,mode):
    path=a.genes/factor/"factor.genes.raw";finished=a.genes/factor/"step2.log"
    limit=time.monotonic()+7200
    while not (path.exists() and finished.exists() and "End time is" in finished.read_text()):
        if time.monotonic()>limit:raise TimeoutError(factor)
        time.sleep(8)
    dest=a.work/(factor+"-"+mode)
    common=[str(a.magma),"--gene-results",str(path)]
    if mode=="marker_default":
        flags=["--set-annot",str(a.prepared/"top-decile.sets")]
    else:
        flags=["--gene-covar",str(a.prepared/"gene-covariates.tsv"),"--model","direction="+("pos" if mode=="linear_positive" else "twosided")]
    with Path(str(dest)+".stdout").open("w") as out:
        subprocess.run([*common,*flags,"--out",str(dest)],stdout=out,stderr=subprocess.STDOUT,check=True)
    lines=Path(str(dest)+".gsa.out").read_text().splitlines()
    direction=next(x for x in lines if x.startswith("# TEST_DIRECTION"))
    records=[];data=[l.split() for l in lines if l.strip() and not l.startswith("#")]
    for line in data[1:]:
        row=dict(zip(data[0],line))
        records.append(dict(factor=factor,mode=mode,cell_type=row["FULL_NAME"].replace("_"," "),test_direction=direction.partition("=")[2].strip(),
                    tested_genes=int(row["NGENES"]),beta=float(row["BETA"]),standardized_beta=float(row["BETA_STD"]),se=float(row["SE"]),p=float(row["P"])))
    if len(records)!=10:raise ValueError(f"Unexpected number of superclusters for {factor} {mode}: {len(records)}")
    return records


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("genes","prepared","magma","paper","work","out","table"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--jobs",type=int,default=4)
    a=p.parse_args();a.work.mkdir(exist_ok=True,parents=True)
    with a.paper.open() as f:
        reported={(r["factor"],r["cell_type"]):float(r["fdr"]) for r in csv.DictReader(f,delimiter="\t") if r["dataset"]=="Siletti et al." and r["region"]=="NonNeuronal"}
    if len(reported)!=30:raise ValueError("Expected 30 published comparisons")
    modes=("linear_positive","linear_twosided","marker_default")
    jobs=[(k,m) for k in FACTORS for m in modes]
    with ThreadPoolExecutor(a.jobs) as workers:
        rows=[r for result in workers.map(lambda job:analyse(a,*job),jobs) for r in result]
    reports={}
    for mode in modes:
        allres=[r for r in rows if r["mode"]==mode]
        shown=[r for r in allres if r["factor"] in FOCAL]
        for r,q in zip(allres,bh([r["p"] for r in allres])):r["bh_6_factors_x_10_cells"]=q
        for r,q in zip(shown,bh([r["p"] for r in shown])):
            r["bh_3_factors_x_10_cells"]=q;r["published_magma_fdr"]=reported[(FOCAL[r["factor"]],r["cell_type"])]
        summaries={}
        for key in ("bh_3_factors_x_10_cells","bh_6_factors_x_10_cells"):
            y=[r["published_magma_fdr"]<.05 for r in shown];pred=[r[key]<.05 for r in shown]
            summaries[key]=dict(compared=len(shown),both_significant=sum(ob and nv for ob,nv in zip(y,pred)),
                                published_only=sum(ob and not nv for ob,nv in zip(y,pred)),
                                reanalysis_only=sum(nv and not ob for ob,nv in zip(y,pred)),
                                both_nonsignificant=sum(not (nv or ob) for ob,nv in zip(y,pred)))
        reports[mode]=summaries
    first=rows[0]
    with a.table.open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(first),delimiter="\t",lineterminator="\n",restval="NA");writer.writeheader();writer.writerows(rows)
    for r in rows:
        if not 0<=r['p']<=1:raise ValueError("Invalid regression probability")
    a.out.write_text(json.dumps(dict(analyses=len(jobs),cell_type_tests=len(rows),reported_cells=len(reported),comparisons=reports,
                                     scope="Ten pooled non-neuronal Siletti superclusters; original gene-by-cluster means and source-implied GWAS N. Separate directional and two-sided sensitivity models. Study CTDs unavailable.",table_sha256=hashlib.sha256(a.table.read_bytes()).hexdigest()),indent=2)+"\n")
if __name__=="__main__":main()
