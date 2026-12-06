"""Exercise the original position-dependent mask, inclusive thresholds, tied TSSs, and failure exits on small labelled inputs."""
import argparse
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys

def write_gct(path,order,rows,columns):
    with path.open("x") as f:
        f.write("#1.2\n"+f"{len(order)}\t{len(columns)}\n"+"Name\tDescription\t"+"\t".join(columns)+"\n")
        for gene in order:f.write(gene+"\t"+gene+"\t"+"\t".join(map(str,rows[gene]))+"\n")

def create(path):
    path.mkdir(parents=True)
    ids=["z","x","b","a","m","y","s","d","k","t"]
    cols=["S3","S1","S4","S2"]
    cnt=[[1,0,2,2],[10,9,0,0],[2,2,2,2],[52,41,0,9],[0,1,4,7],[8,1,2,2],[0,1,0,3],[2,4,1,0],[4,2,2,5],[6,9,2,0]]
    tp=[[.5,.01,.5,.01],[.02,.02,.03,.04],[.1,.4,.1,.3],[.6,0,.12,.6],[.5,.5,0,0],[2,1,7,6],[.1,.001,.01,.1],[.2,.5,.8,0],[.5,.7,.2,.2],[0,.5,.5,.1]]
    counts=dict(zip(ids,cnt));tpm=dict(zip(ids,tp))
    write_gct(path/"counts.gct",ids,counts,cols)
    write_gct(path/"ordered.gct",ids,tpm,cols)
    write_gct(path/"shuffled.gct",list(reversed(ids)),tpm,cols)
    write_gct(path/"missing.gct",ids[:-1],tpm,cols)
    write_gct(path/"thin-counts.gct",ids[:-1],counts,cols)
    write_gct(path/"unpaired.gct",ids[:-1]+["extra"],dict(tpm,extra=tp[-1]),cols)
    write_gct(path/"columns.gct",ids,tpm,list(reversed(cols)))
    (path/"map.tsv").write_text("".join(s+"\tD"+s[1:]+"\n" for s in cols))
    (path/"short-map.tsv").write_text("".join(s+"\tD"+s[1:]+"\n" for s in cols[:-1]))
    with (path/"genes.gtf").open("x") as f:
        for i,g in enumerate(ids):
            st,en=100+i*5,201+i*5; strand="+" if i%2==0 else "-"
            if i in (0,4):st=100
            f.write(f'chr1\ttest\ttranscript\t{st}\t{en}\t.\t{strand}\t.\tgene_id "{g}"; gene_name "{g}"; transcript_id "{g}.1";\n')

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ["source","inputs","out"]:p.add_argument("--"+n,type=Path,required=True)
    p.add_argument("--mode",choices=["direct","native","adapter"],required=True);p.add_argument("--jar",type=Path)
    a=p.parse_args()
    if not a.inputs.exists():create(a.inputs)
    if a.mode!="direct" and not a.jar:p.error("Set the actual Java artifact")
    a.out.mkdir(parents=True)
    records={}
    for name,fn,mode,missing_map,positive in [("ordered-inclusive","ordered","qn",False,True),("reordered-qn","shuffled","qn",False,True),("reordered-tmm","shuffled","tmm",False,True),("short-tpm-tmm","missing","tmm",False,True),("short-tpm-qn","missing","qn",False,False),("short-count-qn","ordered","qn",False,True),("short-count-tmm","ordered","tmm",False,False),("different-genes-same-length","unpaired","tmm",False,False),("unequal-sample-columns","columns","qn",False,False),("unmapped-sample","ordered","tmm",True,False)]:
        dest=a.out/name;i=a.inputs;mf=i/("short-map.tsv" if missing_map else "map.tsv")
        counts=i/("thin-counts.gct" if name.startswith("short-count-") else "counts.gct")
        if a.mode=="direct":
            dest.mkdir();args=[sys.executable,a.source/"qtl/src/eqtl_prepare_expression.py",i/(fn+".gct"),counts,i/"genes.gtf",mf,"audit","--normalization_method",mode,"--sample_frac_threshold","0.5","--count_threshold","2","--tpm_threshold","0.5","-o",dest]
        else:
            args=["java","-Xmx2g","-jar",a.jar,"gtex-pipeline","prepare-expression"+("-original" if a.mode=="adapter" else ""),"--tpm",i/(fn+".gct"),"--counts",counts,"--gtf",i/"genes.gtf","--sample-to-participant",mf,"--normalization-method",mode,"--sample-frac-threshold","0.5","--count-threshold","2","--tpm-threshold","0.5","--prefix","audit","--out",dest]
            if a.mode=="adapter":args+=["--python",sys.executable]
        with (a.out/(name+".log")).open("xb") as f:r=subprocess.run(list(map(str,args)),stdout=f,stderr=subprocess.STDOUT,env=dict(os.environ,OPENBLAS_NUM_THREADS="1"))
        prod=dest/"audit.expression.bed.gz";record=dict(exit=r.returncode,has_output=prod.is_file(),expected_success=positive)
        if prod.is_file():
            with gzip.open(prod,"rt") as f:
                head=f.readline();values=[z.rstrip().split("\t") for z in f]
            if len(set(z[3] for z in values))!=len(values):raise ValueError("Expected unique genes")
            record["ordered_genes"]=[z[3] for z in values]
        records[name]=record
    (a.out/"edges.json").write_text(json.dumps(records,indent=2)+"\n")
    if any(v["expected_success"]!=(v["exit"]==0 and v["has_output"]) or not v["expected_success"] and v["has_output"] for v in records.values()):raise SystemExit(2)

if __name__=="__main__":main()
