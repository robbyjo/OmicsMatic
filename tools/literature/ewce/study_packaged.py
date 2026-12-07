"""Execute reproducible paper-scale EWCE checks with the packaged CLI on the same real P035 inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

PRIMARY=("adult_F2","adult_F4","adult_Hier","adult_F2_Q","adult_F4_Q","adult_F4_ensembl_date_sensitivity",
         "adult_F2_minus_Hier_sensitivity","adult_F4_minus_Hier_sensitivity")
DISPLAY=("adult_F2","adult_F4","adult_Hier")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("jar","inputs","work"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--jobs",type=int,default=3);p.add_argument("--seed",default="1")
    a=p.parse_args();a.work.mkdir(exist_ok=True,parents=True)
    def execute(job):
        source,name=job
        out=a.work/source/name
        out.parent.mkdir(exist_ok=True,parents=True)
        background="background.txt" if source=="expressed" else "homologene-background.txt"
        cmd=["java","-Xmx2g","-jar",str(a.jar),"ewce","enrich","--specificity",str(a.inputs/"specificity.tsv"),
             "--hits",str(a.inputs/"hits"/(name+".txt")),"--background",str(a.inputs/background),"--level","1","--reps","100000",
             "--seed",a.seed,"--bootstrap-sums","true","--out",str(out)]
        with out.with_suffix(".log").open("w") as log:subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    jobs=[("expressed",x) for x in PRIMARY]+[("homologene",x) for x in DISPLAY]
    with ThreadPoolExecutor(a.jobs) as ex:list(ex.map(execute,jobs))
if __name__=="__main__":main()
