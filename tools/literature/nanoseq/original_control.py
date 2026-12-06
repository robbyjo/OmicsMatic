"""Replay original control inputs, standalone software and packaged NanoSeq analyses in named new directories."""
import argparse
import gzip
from pathlib import Path
import os
import shutil
import subprocess
import sys

SUB = {"-a":"50","-c":"0","-n":"3","-m":"5","-x":"5","-b":"5","-d":"2","-f":"0.9","-i":"1","-p":"0","-q":"60","-r":"144","-v":"0.01"}
INDEL = {"-rb":"2","-t3":"135","-t5":"10","-mc":"20","-vaf":"0.2","-a":"50","-c":"0.02"}
WHOLE_INDEL = {"--rb":"2","--t3":"135","--t5":"10","-z":"20","-v":"0.2","-a":"50","-c":"0.02"}


def options(values):
    return [value for pair in values.items() for value in pair]


def run(argv, cwd, env, name):
    with (cwd/(name+".log")).open("xb") as f:
        process=subprocess.run([str(x) for x in argv],env=env,cwd=cwd,stdout=f,stderr=subprocess.STDOUT)
    if process.returncode:raise RuntimeError(f"{name} exit {process.returncode}; inspect {cwd}/{name}.log")


def stage_args(test):
    return {"cov":["--include","1"],"part":["-n","1"],"dsa":["-C",test/"SNP.sorted.bed.gz","-D",test/"NOISE.sorted.bed.gz"],
            "var":options(SUB),"indel":options(WHOLE_INDEL),"post":["--name","genuine"]}


def full(test, w, env):
    for name,bam in [("genuine",test/"duplex.bam"),("constructed",w/"positive/software-positive.bam")]:
        dest=w/("full-"+name);dest.mkdir()
        for stage,args in stage_args(test).items():
            run(["runNanoSeq.py","--out",dest,"-A",test/"normal.bam","-B",bam,"-R",w/"real/ref.fa",stage,*args],dest,env,stage)
            with (dest/"status").open("a") as f:f.write(stage+" 0\n")


def direct(test,w,env,python):
    w.mkdir();real=w/"real";real.mkdir()
    ref=real/"ref.fa"
    with gzip.open(test/"hs37d5.fa.gz","rb") as src,ref.open("xb") as out:shutil.copyfileobj(src,out)
    shutil.copyfile(test/"hs37d5.fa.fai",real/"ref.fa.fai")
    positive=w/"positive"
    run([python,Path(__file__).with_name("original_positive.py"),"--in-bam",test/"duplex.bam","--fasta",ref,"--work",positive],w,env,"artificial-input")
    for d,bam,cand,ind in [(real,test/"duplex.bam","candidate.bed.gz","original"),(positive,positive/"software-positive.bam","candidates.bed.gz","truth")]:
        table=d/"table.bed.gz"
        run(["dsa","-A",test/"normal.bam","-B",bam,"-C",test/"SNP.sorted.bed.gz","-D",test/"NOISE.sorted.bed.gz",
             "-R",ref,"-r","1","-b","1000000","-e","1005000","-Q","30","-O","table.bed"],d,env,"dsa")
        run(["variantcaller","-B",table,*options(SUB),"-O","calls.var","-U","cov.bed"],d,env,"caller")
        run(["indelCaller_step1.pl",*options(INDEL),"-o",cand,table],d,env,"stage1")
        run(["indelCaller_step2.pl","-t","-o",ind,"-r",ref,"-b",bam,cand],d,env,"stage2")
        run(["indelCaller_step3.R",ref,ind+".vcf.gz",test/"normal.bam",INDEL["-vaf"]],d,env,"stage3")
        for sub,files in [("dsa",{"1.dsa.bed.gz":table}),("var",{"1.var":d/"calls.var","1.cov.bed.gz":d/"cov.bed.gz"})]:
            stage=d/"gather/tmpNanoSeq"/sub;stage.mkdir(parents=True)
            for name,input_path in files.items():shutil.copyfile(input_path,stage/name)
            (stage/"nfiles").write_text("1\n");(stage/"1.done").touch()
        (d/"gather/tmpNanoSeq/post").mkdir()
        run(["runNanoSeq.py","--out",d/"gather","-A",test/"normal.bam","-B",bam,"-R",ref,"post","--name","original"],d,env,"post")
    shutil.copyfile(test/"duplex.neat.bam",real/"dedup.bam")
    run(["samtools","index",real/"dedup.bam"],real,env,"dedup-index")
    panel=real/"panel.bed";panel.write_text("1\t1001500\t1003000\n")
    for name,args in [("genuine-eff",[]),("genuine-panel",["-p",panel])]:
        run(["efficiency_nanoseq.pl","-d",real/"dedup.bam","-x",test/"duplex.bam","-r",ref,"-o",name,*args],real,env,name)
    full(test,w,env)


def packaged(test,w,env,runtime,jar,q):
    q.mkdir()
    def call(stage,group,name,args,original=False):
        runtime_args=["--runtime-dir",runtime] if original else []
        run(["java","-jar",jar,"nanoseq",stage,*args,*runtime_args,"--out",group/name],group,env,name)
    for op,input_name,output in [("tag-bundles-original","pre.bam","tagged"),("sample-bundles-original","duplex.bam","sampled")]:
        call(op,q,output,["--bam",test/input_name],True)
    for key,values in [("sub",SUB),("indel",INDEL)]:
        (q/(key+".tsv")).write_text("".join(k+"\t"+v+"\n" for k,v in values.items()))
    ref=w/"real/ref.fa";normal=test/"normal.bam"
    for name,bam in [("real",test/"duplex.bam"),("positive",w/"positive/software-positive.bam")]:
        d=q/name;d.mkdir()
        call("site-table-original",d,"site",["--normal",normal,"--duplex",bam,"--reference",ref,"--region","1","--begin","1000000","--end","1005000",
             "--snp-mask",test/"SNP.sorted.bed.gz","--noise-mask",test/"NOISE.sorted.bed.gz","--base-quality","30"],True)
        call("call-substitutions-original",d,"sub",["--sites",d/"site/sites.bed.gz","--parameters",q/"sub.tsv"],True)
        call("call-indels-original",d,"indel",["--sites",d/"site/sites.bed.gz","--duplex",bam,"--normal",normal,"--reference",ref,"--parameters",q/"indel.tsv"],True)
        manifest=d/"calls.list";manifest.write_text("sub/variants.var\n")
        call("collect-calls",d,"collect",["--calls",manifest])
        call("burden",d,"burden",["--variants",d/"collect/variants.csv","--contexts",d/"collect/pyrvsmask.csv","--burdens",d/"collect/burdens.csv"])
    for name,args in [("efficiency",[]),("panel",["--panel",w/"real/panel.bed"])]:
        call("efficiency",q,name,["--duplex",test/"duplex.bam","--dedup",w/"real/dedup.bam","--reference-index",w/"real/ref.fa.fai",*args])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=["original","packaged","whole-original"])
    for key in ("test","work","runtime"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--pysam-python",type=Path,default=Path(sys.executable))
    p.add_argument("--jar",type=Path);p.add_argument("--qualified",type=Path)
    a=p.parse_args();test=a.test.resolve();w=a.work.resolve();runtime=a.runtime.resolve()
    env=dict(os.environ,PATH=str(runtime)+os.pathsep+os.environ["PATH"])
    if a.operation=="original":direct(test,w,env,a.pysam_python.resolve())
    elif a.operation=="whole-original":full(test,w,env)
    elif a.jar is None or a.qualified is None:p.error("packaged requires --jar and --qualified")
    else:packaged(test,w,env,runtime,a.jar.resolve(),a.qualified.resolve())


if __name__=="__main__":main()
