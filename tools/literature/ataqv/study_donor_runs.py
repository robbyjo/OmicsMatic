"""Run and compare QCs on the five donors' six reported liver cell classes from the public read prefix."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("root","out","bin-dir","jar"):p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--engine",choices=["direct","native","original"],required=True);p.add_argument("--workers",type=int,default=5)
    a=p.parse_args();a.out.mkdir(exist_ok=False)
    tasks=[r for r in json.loads((a.root/"pseudobulk/cases.private.json").read_text()) if r["cell_type"]!="B-cells"]
    assert len(tasks)==30
    def one(r):
        group=r["case"];cell=r["cell_type"];bam=a.root/"pseudobulk"/(group+".bam")
        ann=a.root/"annotations";peaks=ann/(cell+".bed");tss=ann/"gencode32-gene-tss.bed"
        prof=group.split("_")[0] in ("D01","D02") and cell in ("LSEC","Hepatocytes")
        if a.engine=="direct":
            cmd=[a.bin_dir/"ataqv","--ignore-read-groups","--name","study_pseudobulk","--threads","1",
                 "--peak-file",peaks,"--metrics-file",a.out/(group+".json")]
            if prof:cmd.extend(["--tss-file",tss])
            cmd.extend(["human",bam])
        else:
            cmd=["java","-Xmx2g","-jar",a.jar,"ataqv","metrics" if a.engine=="native" else "qc-original","--bam",bam,
                 "--organism","human","--peaks",peaks,"--ignore-read-groups","--name","study_pseudobulk","--out",a.out/group]
            if prof:cmd.extend(["--tss",tss])
            if a.engine=="original":cmd.extend(["--bin-dir",a.bin_dir,"--threads","1"])
        with (a.out/(group+".log")).open("w") as f:
            subprocess.run([str(p) for p in cmd],stdout=f,stderr=subprocess.STDOUT,check=True)
    with ThreadPoolExecutor(a.workers) as pool:list(pool.map(one,tasks))


if __name__=="__main__":main()
