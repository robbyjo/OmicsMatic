"""Run both authentic four-library P001 design sensitivities through both packaged entries."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import subprocess


def run(stage,jar,sha,extremities=False):
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==sha
    root=stage.resolve()/"analysis"
    manifest=root/"bams.tsv"
    manifest.write_text("sample\tbam\n"+"".join(f"GSM819613{i}\tGSM819613{i}/align.bam\n" for i in range(1,5)))
    def execute(pair):
        program,mode,extremity=pair
        name=program+"-"+mode+("" if extremity=="auto" else "-"+extremity)
        cmd=["java","-Xmx6g","-jar",str(jar),"ribowaltz",program]
        cmd+=(["--bams",str(manifest),"--r-library",str(Path.home()/".local/opt/omicsmatic/ribowaltz/2.0/R-library")] if program=="original" else ["--reads",str(root/"reads.tsv.gz")])
        cmd+=["--annotation",str(root/"annotation.tsv"),"--flanking","6","--start","true","--extremity",extremity]
        cmd+=(["--length-filter","custom","--min-length","27","--max-length","31"] if mode=="figure" else ["--length-filter","periodicity","--periodicity-threshold","50"])
        cmd+=["--out",str(root/name)]
        with (root/(name+".log")).open("w") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
    with ThreadPoolExecutor(4) as pool:list(pool.map(execute,([("profile","figure",e) for e in ("5end","3end")] if extremities else [(p,m,"auto") for p in ("profile","original") for m in ("figure","periodicity")])))

if __name__=="__main__":
    a=argparse.ArgumentParser();a.add_argument("stage",type=Path);a.add_argument("jar",type=Path);a.add_argument("--sha256",required=True)
    a.add_argument("--extra-extremities",action="store_true")
    x=a.parse_args();run(x.stage,x.jar,x.sha256,x.extra_extremities)
