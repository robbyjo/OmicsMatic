"""Run the original packaged bin stage and compare all stored GEF and native TSV values."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import subprocess
import sys

SAMPLES=("GSM8874476","GSM8874477","GSM8874478","C01939A4")


def main(a):
    with a.jar.open("rb") as stream:
        assert hashlib.file_digest(stream,"sha256").hexdigest()==a.sha256
    a.out.mkdir(mode=0o700,parents=True,exist_ok=True)
    a.receipts.mkdir(mode=0o700,parents=True,exist_ok=True)
    scripts=Path(__file__).parent

    def run(sample):
        face=sample=="C01939A4"
        source=a.face_gem if face else a.refs/(sample+".tissue.gem.gz")
        width="50" if face else "40"
        out=a.out/sample
        if a.mode=="run":
            with (a.out/(sample+".log")).open("x") as logfile:
                subprocess.run(["java","-XX:ActiveProcessorCount=4","-Xmx2g","-jar",a.jar,
                    "saw","bin-original","--input",source,"--bins",width,"--threads","4",
                    "--runtime-dir",a.runtime,"--out",out],stdout=logfile,stderr=logfile,check=True)
        else:
            assert a.native and a.databases
            database=a.databases/(sample+".db")
            prefix=sample+"-"+a.sha256[:8]+"-"
            subprocess.run([sys.executable,scripts/"study_official.py","--gef",out/"bins.gef",
                "--database",database,"--bin-size",width,"--out",a.receipts/(prefix+"packaged-gef.json")],check=True)
            subprocess.run([sys.executable,scripts/"study_tissue.py","--gem",source,"--native",a.native/(sample+"-bins"),
                "--database",database,"--bin-size",width,"--out",a.receipts/(prefix+"native-bins.json")],check=True)
    with ThreadPoolExecutor(a.jobs) as pool:
        list(pool.map(run,a.samples))


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode",choices=["run","compare"],required=True)
    for opt in ("jar","refs","face-gem","out","receipts","runtime"):
        ap.add_argument("--"+opt,type=Path,required=True)
    for opt in ("native","databases"):
        ap.add_argument("--"+opt,type=Path)
    ap.add_argument("--samples",nargs="+",choices=SAMPLES,default=SAMPLES)
    ap.add_argument("--sha256",required=True)
    ap.add_argument("--jobs",type=int,default=2)
    main(ap.parse_args())
