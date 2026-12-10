"""Run both Bowtie 1.3.1 passes directly on a complete P001 wild-type lane."""
import argparse
from pathlib import Path
import subprocess

def direct(stage, threads):
    out=stage/"direct"
    out.mkdir()
    reads=stage/"prep/posttrim.fastq"
    rr=stage/"direct-index/rrna"
    tx=stage/"direct-index/transcripts"
    retained=out/"nonrrna.fastq"
    def run(stem,flags,ref,inp):
        with (out/(stem+".log")).open("wb") as log:
            subprocess.run(["bowtie","-p",str(threads),*flags,"--sam","--no-unal",str(ref),str(inp),str(out/(stem+".sam"))],
                           stderr=log,stdout=log,check=True)
    run("rrna",["-k","1","-v","2","--un",str(retained)],rr,reads)
    run("transcript",["-y","-a","-m","1","-v","2","--norc","--best","--strata",
                      "--un",str(out/"transcript-unmapped.fastq"),"--max",str(out/"transcript-suppressed.fastq")],tx,retained)

if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("stage",type=Path)
    parser.add_argument("--threads",type=int,default=8)
    args=parser.parse_args()
    direct(args.stage.resolve(),args.threads)
