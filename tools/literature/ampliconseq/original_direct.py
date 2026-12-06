"""Run the unmodified 1.0 Nextflow workflow directly on restored human libraries."""
import argparse
import json
import os
from pathlib import Path
import subprocess

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("nextflow","source","runtime","samples","panel","fasta","out"):p.add_argument("--"+key,required=True,type=Path)
    p.add_argument("--caller",default="VarDict",choices=["VarDict","HaplotypeCaller","Mutect2"]);p.add_argument("--af",type=float,default=.01)
    a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    config=out/"backend.config";guest=str((a.runtime/"bin/exec").resolve()).replace("'","\\'")
    config.write_text("process.shell = ['"+guest+"', '/bin/bash', '-ue']\nexecutor.cpus = 12\nexecutor.memory = '64 GB'\n")
    params={"samples":str(a.samples.resolve()),"amplicons":str(a.panel.resolve()),"referenceGenomeFasta":str(a.fasta.resolve()),"variantCaller":a.caller,"minimumAlleleFraction":a.af,"outputDir":str(out/"published")}
    (out/"params.json").write_text(json.dumps(params,indent=2)+"\n")
    env={**os.environ,"NXF_ANSI_LOG":"false","NXF_DISABLE_CHECK_LATEST":"true","NXF_HOME":str(out/"nxf-home"),"AMPLICONSEQ_SOURCE_BIN":str((a.source/"bin").resolve()),"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}
    cmd=[str(a.nextflow.resolve()),"-log",str(out/"nextflow.log"),"run",str((a.source/"ampliconseq.nf").resolve()),"-params-file",str(out/"params.json"),"-c",str(config),"-work-dir",str(out/"tasks"),"-with-trace",str(out/"trace.tsv")]
    with (out/"console.log").open("wb") as log:r=subprocess.run(cmd,env=env,stdout=log,stderr=subprocess.STDOUT,cwd=out)
    (out/"exit.json").write_text(json.dumps({"exit":r.returncode,"caller":a.caller,"minimumAlleleFraction":a.af})+"\n")
    raise SystemExit(r.returncode)

if __name__=="__main__":main()
