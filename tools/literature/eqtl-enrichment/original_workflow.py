"""Run unmodified release v1.0 on two matched BMMC annotations and a three-chromosome EUR background."""
import argparse
import csv
import json
import os
from pathlib import Path
import subprocess

METHODS=("scE2G_multiome","distance")
MATCHES=(("BMMC22_B1_B","B","B1_B"),("BMMC22_NK","NK","NK"))
DISTANCES=(10,100,250,1000)
def table(path,rows):
    with path.open("w",newline="") as f:csv.writer(f,delimiter="\t",lineterminator="\n").writerows(rows)

def targets(out):
    result=[]
    for method in METHODS:
        folder=out/method
        for lo,hi in zip([0,*DISTANCES[:-1],0],[*DISTANCES,30000]):
            result.append(folder/"enrichmentTables"/f"enrichmentTable.{lo}to{hi}Kb.tsv")
        result.extend([folder/"enrichmentTables/enrichmentTable.acrossThresholds.tsv.gz",
                       folder/"recallTables/recallTable.byDistance.tsv",folder/"recallTables/recallTable.acrossThresholds.tsv.gz",
                       folder/"enrichmentRecallTables/AllMatches.tsv"])
        for cell,tissue,_ in MATCHES:result.append(folder/"enrichmentRecallTables"/f"GTExTissue{tissue}.Biosample{cell}.tsv")
    return result

def prepare(root,runtime):
    inputs=root/"inputs";src=runtime/"source"
    methodfile=inputs/"methods.tsv";predfile=inputs/"predictions.tsv"
    table(methodfile,[["method","boolean","inverse_predictor","pred_name_long","threshold","score_col","color"],
          [METHODS[0],"FALSE","FALSE","scE2G (Multiome)",0.177,"E2G.Score.qnorm","#792374"],
          [METHODS[1],"FALSE","TRUE","Distance on released scE2G intervals",54190,"distance","#96a0b3"]])
    table(predfile,[["biosample","GTExTissue",*METHODS],*[[b,t,str(inputs/(c+".tsv.gz")),str(inputs/(c+".tsv.gz"))] for b,t,c in MATCHES]])
    results=root/"direct"/"results"
    annot=src/"resources/genome_annotation"
    opts=dict(outDir=str(results),methodsTable=str(methodfile),predictionsTable=str(predfile),methods=list(METHODS),eQTLVariants=str(inputs/"eqtl.tsv.gz"),
              baseDir=str(src),chrSizes=str(annot/"GRCh38_EBV.chrom.sizes.tsv"),partition=str(annot/"PartitionCombined.bed"),
              TSS_reference=str(annot/"CollapsedGeneBounds.hg38.intGENCODEv43.TSS500bp.bed6"),bgVariants=str(inputs/"background.regional.bed"),
              distances=list(DISTANCES),recalls=[0.03,0.05,0.1],thresholdPIP=0.5,thresholdPval=0.05,nThresholdSteps=10)
    direct=results.parent;direct.mkdir(exist_ok=True)
    config=direct/"config.json";config.write_text(json.dumps(opts,indent=2)+"\n")
    return src,config,results

def main(root,runtime,cores):
    src,config,results=prepare(root,runtime)
    env=dict(os.environ,PATH=str(runtime/"bin")+":"+os.environ["PATH"],OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1")
    dest=targets(results);cmd=[str(runtime/"bin/snakemake"),"--snakefile",str(src/"workflow/Snakefile"),"--configfile",str(config),
        "--cores",str(cores),"--notemp","--rerun-incomplete","--latency-wait","15",*map(str,dest)]
    subprocess.run(cmd,cwd=results.parent,env=env,check=True)
    for path in dest:
        if not path.is_file() or not path.stat().st_size:raise ValueError("Missing original result "+path.name)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True)
    p.add_argument("--runtime",type=Path,required=True);p.add_argument("--cores",type=int,default=3);a=p.parse_args()
    main(a.root.resolve(),a.runtime.resolve(),a.cores)
