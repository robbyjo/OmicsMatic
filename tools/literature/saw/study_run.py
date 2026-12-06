"""Run the packaged SAW commands on the complete released tissue GEMs and adjusted cells."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import subprocess


def main(a):
    with a.jar.open("rb") as f:assert hashlib.file_digest(f,"sha256").hexdigest()==a.sha256
    a.out.mkdir(exist_ok=True,mode=0o700,parents=True)
    def run(sample):
        output=a.out/(sample+"-"+a.mode);logfile=output.with_suffix(".log")
        if a.mode=="cells":
            mode="cell-summary";options=["--h5ad",a.refs/(sample+".adjusted.cellbin.h5ad")]
            if sample=="GSM8874478":options+=["--export-matrix","true"]
        else:
            mode="bin-expression"
            if sample.startswith("GSM"):
                options=["--gem",a.refs/(sample+".tissue.gem.gz"),"--bin-size","40"]
            else:
                assert a.face_gem and sample=="C01939A4"
                options=["--gem",a.face_gem,"--bin-size","50"]
        with logfile.open("x") as log:
            cmd=["java","-XX:ActiveProcessorCount=4","-Xmx5g","-jar",a.jar,"saw",mode,*options,"--out",output]
            subprocess.run(list(map(str,cmd)),stdout=log,stderr=log,check=True)
    with ThreadPoolExecutor(a.jobs) as pool:list(pool.map(run,a.samples))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","refs","out"):ap.add_argument("--"+key,type=Path,required=True)
    ap.add_argument("--face-gem",type=Path);ap.add_argument("--sha256",required=True)
    ap.add_argument("--samples",nargs="+",required=True);ap.add_argument("--jobs",type=int,default=1)
    ap.add_argument("--mode",choices=["cells","bins"],required=True)
    main(ap.parse_args())
