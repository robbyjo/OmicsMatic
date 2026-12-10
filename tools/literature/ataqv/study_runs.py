"""Run the published-source ataqv and native study controls on matched measured inputs."""
import argparse
import concurrent.futures as cf
from pathlib import Path
import subprocess

MASKS=("Hepatocytes","LSEC","Kupffer","Cholangiocytes","NK-T","Mesenchymal")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("bam-dir","annotation-dir","out","bin-dir"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--jar",type=Path);p.add_argument("--engine",choices=("direct","original","native"),required=True)
    p.add_argument("--workers",type=int,default=2);a=p.parse_args()
    if a.engine!="direct" and not a.jar:p.error("Provide --jar for the packaged engines.")
    a.out.mkdir(exist_ok=False,parents=True)
    tasks=[("all","consensus",True),("selected","consensus",True)]+[("selected",mask,False) for mask in MASKS]
    def run(task):
        sample,mask,profile=task;label=sample+"-"+mask
        bam=a.bam_dir/(sample+".bam");peaks=a.annotation_dir/(mask+".bed");tss=a.annotation_dir/"gencode32-gene-tss.bed"
        if a.engine=="direct":
            cmd=[a.bin_dir/"ataqv","--ignore-read-groups","--name","study_well1","--threads","4" if profile else "2",
                 "--peak-file",peaks,"--metrics-file",a.out/(label+".json")]
            if profile:cmd.extend(["--tss-file",tss])
            cmd.extend(["human",bam])
        else:
            cmd=["java","-Xmx4g","-jar",a.jar,"ataqv","qc-original" if a.engine=="original" else "metrics",
                 "--bam",bam,"--organism","human","--peaks",peaks,"--ignore-read-groups","--name","study_well1",
                 "--out",a.out/label]
            if a.engine=="original":cmd.extend(["--bin-dir",a.bin_dir,"--threads","4" if profile else "2"])
            if profile:cmd.extend(["--tss",tss])
        with (a.out/(label+".log")).open("w") as log:
            subprocess.run([str(x) for x in cmd],stdout=log,stderr=subprocess.STDOUT,check=True)
    with cf.ThreadPoolExecutor(a.workers) as pool:list(pool.map(run,tasks))


if __name__=="__main__":main()
