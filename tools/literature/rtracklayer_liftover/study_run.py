"""Run two independent R references, the two original adapters and native range conversion."""
import argparse
import hashlib
import json
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--stage",type=Path,required=True)
    ap.add_argument("--jar",type=Path,required=True)
    ap.add_argument("--jar-sha256",required=True)
    ap.add_argument("--r162",type=Path,required=True)
    ap.add_argument("--r172",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    a=ap.parse_args()
    with a.jar.open("rb") as handle:
        if hashlib.file_digest(handle,"sha256").hexdigest()!=a.jar_sha256:
            raise ValueError("Distribution JAR SHA-256 mismatch")
    stage=a.stage.resolve()
    out=a.out.resolve()
    out.mkdir(parents=True,exist_ok=True)
    jar=str(a.jar.resolve())
    chain=str(stage/"hg19ToHg38.over.chain")
    source=str(Path(__file__).resolve().with_name("study_original.R"))
    editions={"162":("1.62.0",str(a.r162.resolve())),"172":("1.72.0",str(a.r172.resolve()))}
    java=["java","-XX:ActiveProcessorCount=2","-Xmx8g","-jar",jar,"liftover-r"]
    calls=[]
    for panel in ("points","allele-spans"):
        input_path=str(stage/"panel"/(panel+".tsv"))
        for short,(ver,rscript) in editions.items():
            loc=out/(panel+"-direct"+short)
            calls.append((loc,[rscript,"--vanilla",source,input_path,chain,ver,str(loc)]))
            loc=out/(panel+"-packaged"+short)
            calls.append((loc,java+["ranges-original","--chain",chain,"--input",input_path,"--edition",ver,"--rscript",rscript,"--out",str(loc)]))
        loc=out/(panel+"-native")
        calls.append((loc,java+["ranges","--chain",chain,"--input",input_path,"--out",str(loc)]))
    def run(call):
        loc,cmd=call
        if loc.exists():
            raise ValueError("Expected new output: "+str(loc))
        with (out/(loc.name+".log")).open("w") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True,env={**os.environ,"OMP_NUM_THREADS":"1","OPENBLAS_NUM_THREADS":"1"})
        for file in ("ranges.tsv","counts.tsv"):
            if not (loc/file).is_file():
                raise ValueError("Missing science output: "+str(loc/file))
    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(run,calls))
    (out/"run.json").write_text(json.dumps({"jar_sha256":a.jar_sha256,"case_dirs":[loc.name for loc,_ in calls]},indent=2)+"\n")

if __name__=="__main__":
    main()
