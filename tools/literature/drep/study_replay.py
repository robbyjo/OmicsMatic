"""Repeat the soil study dereplication and the two native checks from generation-locked study inputs."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys

from study_soil_inputs import prepare


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","runtime","references","work","receipt"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    jar,runtime,refs,work,out=(v.resolve() for v in (a.jar,a.runtime,a.references,a.work,a.receipt))
    work.mkdir(parents=True,exist_ok=False)
    prepared=work/"soil"
    prepare(refs,prepared)
    fastas=sorted((prepared/"fastas").glob("*.fa"))
    if len(fastas)!=10:
        raise ValueError("Expected the ten positively identified Danish soil Nitrosotalea assemblies")
    listing=work/"fastas.txt"
    listing.write_text("".join(str(f)+"\n" for f in fastas))
    env=dict(os.environ,PATH=str(runtime/"bin")+os.pathsep+os.environ["PATH"],MPLBACKEND="Agg",PYTHONNOUSERSITE="1")
    direct,pack=work/"original-soil",work/"packaged-soil"
    quality=prepared/"genomeInfo.csv"
    subprocess.run([runtime/"bin/dRep","dereplicate",direct,"-g",*fastas,"--genomeInfo",quality,
                    "-pa",".90","-sa",".95","-nc",".4","--S_algorithm","ANImf","-p","2"],check=True,env=env)
    subprocess.run(["java","-jar",jar,"drep","dereplicate-original","--genomes",listing,
                    "--genome-info",quality,"--primary-ani","0.90","--secondary-ani","0.95",
                    "--minimum-coverage","0.4","--algorithm","ANImf","--processors","2",
                    "--runtime-dir",runtime,"--out",pack],check=True,env=env)
    subprocess.run([sys.executable,Path(__file__).with_name("study_comparison.py"),"--jar",jar,
                    "--book",refs/"P037-supplement-tables1-5.xlsx","--soil-sources",prepared/"sources.json",
                    "--direct",direct,"--packaged",pack,"--out",work/"native","--receipt",out],check=True,env=env)
    print(json.loads(out.read_bytes())["status"])


if __name__=="__main__":
    main()
