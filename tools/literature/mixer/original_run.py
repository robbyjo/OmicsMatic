"""Run the release's partial-overlap chr21 simulation and the four original MiXeR fit/test operations."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import os
from pathlib import Path
import subprocess

ROOT = Path.home()/".local/opt/omicsmatic/mixer/1.3.0"
ENV = dict(os.environ,OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")


def run(command, log):
    with log.open("w") as stream:
        subprocess.run([str(q) for q in command],stdout=stream,stderr=subprocess.STDOUT,check=True,env=ENV)


def prepare(bench, refs, runtime, existing):
    bench.mkdir(parents=True,exist_ok=existing)
    prefix=bench/"partial"
    hap=refs/"reference/hapgen/chr21"
    if not existing:
        run([runtime/"bin/simu_linux","--qt","--bfile",hap,"--seed","123","--causal-n",50,50,50,
             "--trait1-sigsq",1,1,0,"--trait2-sigsq",1,0,1,"--num-components","3","--out",prefix,"--num-traits","2"],bench/"simu.log")
    for n in (1,2):
        base=bench/f"partial.{n}"
        if not existing:
            run([runtime/"bin/plink2","--bfile",hap,"--glm","--pheno",bench/"partial.pheno","--pheno-name",f"trait{n}",
                 "--threads",4,"--out",base],bench/f"plink.{n}.log")
        src=bench/f"partial.{n}.trait{n}.glm.linear"
        with src.open() as f,(bench/f"partial.{n}.sumstats").open("x") as out:
            reader=csv.DictReader(f,delimiter="\t")
            out.write("SNP\tA1\tA2\tN\tZ\n")
            for row in reader:
                out.write("\t".join(row[k] for k in ("ID","REF","ALT","OBS_CT","T_STAT"))+"\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runtime",type=Path,default=ROOT)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--bench",type=Path,required=True)
    p.add_argument("--existing-glm",action="store_true",help="Use already generated binary-identical original GLM tables.")
    p.add_argument("--skip-prepare",action="store_true")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--jar",type=Path,help="Replay equivalent operations through the project JAR.")
    a=p.parse_args()
    refs=a.refs.resolve();bench=a.bench.absolute();rt=a.runtime.resolve(strict=True);out=a.out.absolute()
    if not a.skip_prepare:prepare(bench,refs,rt,a.existing_glm)
    out.mkdir(parents=True,exist_ok=False)
    panel=refs/"reference/ldsc/1000G_EUR_Phase3_plink"
    command_log={}
    def stage(mode,n,rep):
        label=f"partial.{n}.{mode}.rep{rep}" if n else f"partial.{mode}.rep{rep}"
        dest=out/label
        opts=["--bim-file",str(panel/"1000G.EUR.QC.@.bim"),"--ld-file",str(panel/"1000G.EUR.QC.@.run4.ld"),
              "--chr2use","21","--threads","1","--seed","123","--trait1-file",str(bench/f"partial.{n or 1}.sumstats")]
        if mode.endswith("2"): opts+=["--trait2-file",str(bench/"partial.2.sumstats")]
        if mode.startswith("fit"): opts+=["--extract",str(panel/f"1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep{rep}.snps")]
        def result(name):
            return str(out/name/"original/model.json") if a.jar else str(out/(name+".json"))
        if mode=="fit2":
            for i in (1,2):opts+=[f"--trait{i}-params" if a.jar else f"--trait{i}-params-file",result(f"partial.{i}.fit1.rep{rep}")]
        if mode.startswith("test"):
            dependency=f"partial.{n}.fit1.rep{rep}" if n else f"partial.fit2.rep{rep}"
            opts+=["--load-params" if a.jar else "--load-params-file",result(dependency)]
        if a.jar:
            cmd=["java","-jar",str(a.jar.resolve(strict=True)),"mixer",mode,"--runtime-dir",str(rt),*opts,"--out",str(dest)]
        else:
            cmd=[str(rt/"bin/python"),str(rt/"precimed/mixer.py"),mode,"--lib",str(rt/"lib/libbgmg.so"),*opts,"--out",str(dest)]
        command_log[label]=cmd
        run(cmd,out/(label+".console.log"))
    with ThreadPoolExecutor(max_workers=4) as pool:
        for phase in ([("fit1",n,r) for r in (1,2) for n in (1,2)],
                      [("fit2",None,r) for r in (1,2)]+[("test1",n,r) for r in (1,2) for n in (1,2)],
                      [("test2",None,r) for r in (1,2)]):
            futures=[pool.submit(stage,*work) for work in phase]
            for f in futures:f.result()
    (out/"commands.json").write_text(json.dumps(command_log,indent=2)+"\n")


if __name__=="__main__":
    main()
