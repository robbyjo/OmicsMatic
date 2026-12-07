"""Run the authors' v1.0 Snakemake pipeline directly on the deposited GM12878/LCL comparison."""
import argparse
import json
import os
from pathlib import Path
import subprocess

from adapter_lcl_inputs import METHOD


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("source","bin-dir","panel","background","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--cores",type=int,default=2)
    o=p.parse_args()
    d=o.out.resolve()
    d.mkdir(parents=True,exist_ok=False)
    panel=o.panel.resolve()
    source=o.source.resolve()
    predictions=d/"samples.tsv"
    predictions.write_text("biosample\t"+METHOD+"\tGTExTissue\nGM12878\t"+str(panel/"gm12878.chr22.tsv.gz")+"\tLCL\n")
    refs=source/"resources/genome_annotation"
    config={"baseDir":str(source),"outDir":str(d/"results"),"methodsTable":str(panel/"methods.tsv"),
            "predictionsTable":str(predictions),"methods":[METHOD],"eQTLVariants":str(panel/"eqtl.chr22.tsv.gz"),
            "bgVariants":str(o.background.resolve()),"chrSizes":str(refs/"GRCh38_EBV.chrom.sizes.tsv"),
            "partition":str(refs/"PartitionCombined.bed"),"TSS_reference":str(refs/"CollapsedGeneBounds.hg38.intGENCODEv43.TSS500bp.bed6"),
            "thresholdPIP":0.5,"thresholdPval":0.05,"distances":[10,100,250,1000],"nThresholdSteps":50,"recalls":[.03,.05,.1]}
    cfg=d/"config.json";cfg.write_text(json.dumps(config,indent=2))
    root=d/"results"/METHOD
    targets=[root/"enrichmentTables"/("enrichmentTable."+ds+"Kb.tsv") for ds in ["0to10","10to100","100to250","250to1000","0to30000"]]
    targets.extend(root/rel for rel in ("enrichmentTables/enrichmentTable.acrossThresholds.tsv.gz","recallTables/recallTable.byDistance.tsv",
        "recallTables/recallTable.acrossThresholds.tsv.gz","enrichmentRecallTables/GTExTissueLCL.BiosampleGM12878.tsv","enrichmentRecallTables/AllMatches.tsv"))
    env=os.environ.copy();env["PATH"]=str(o.bin_dir.resolve())+os.pathsep+env["PATH"]
    cmd=[str(o.bin_dir.resolve()/"snakemake"),*map(str,targets),"--snakefile",str(source/"workflow/Snakefile"),
         "--configfile",str(cfg),"--cores",str(o.cores),"--latency-wait","15"]
    with (d/"run.log").open("w") as log:
        subprocess.run(cmd,cwd=d,env=env,stdout=log,stderr=subprocess.STDOUT,check=True)


if __name__=="__main__":
    main()
