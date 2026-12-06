"""Exercise unavailable SAW release/runtime requests and original small-image chunk recovery."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.error
import urllib.request


def run(jar,runtime,gef,mask,work,out):
    work.mkdir(exist_ok=False,parents=True)
    cases={}
    def probe(name,op,args,code,need):
        dest=work/name
        result=subprocess.run(["java","-jar",jar,"saw",op,*args,"--out",dest],capture_output=True,text=True)
        diag=(result.stdout+result.stderr)
        for file in [dest/"runtime-error.txt",dest/"WARNINGS.md"]:
            if file.is_file():diag+=file.read_text()
        if result.returncode!=code or not all(s in diag for s in need):
            raise ValueError(name+" unexpected exit or diagnosis: "+diag[-1200:])
        science=[p.name for p in dest.glob("*.gef")]
        if code and science:raise ValueError("Unsuccessful operation published scientific data")
        cases[name]={"exit":code,"diagnostic_phrases":need,"scientific_outputs":science}
    base=["--input",gef,"--bins","1,20","--runtime-dir",runtime]
    probe("unavailable-historic","bin-original",base+["--release","7.0.0"],3,["7.0.0","7.0.1"])
    probe("unavailable-runtime","bin-original",["--input",gef,"--runtime-dir",work/"absent-runtime"],3,[])
    cell=["--input",gef,"--cell-mask",mask,"--threads","4","--runtime-dir",runtime]
    probe("native-512-correction-failure","cells-original",cell,2,["n_jobs == 0","--adjust false"])
    probe("unadjusted-recovery","cells-original",cell+["--adjust","false"],0,["Unadjusted"])
    if cases["unadjusted-recovery"]["scientific_outputs"]!=["cellbin.gef"]:
        raise ValueError("Unadjusted control is incomplete")
    status={}
    token=json.load(urllib.request.urlopen("https://auth.docker.io/token?service=registry.docker.io&scope=repository:stomics/saw:pull",timeout=45))["token"]
    for tag in ("07.0.0","07.0.1"):
        url="https://registry-1.docker.io/v2/stomics/saw/manifests/"+tag
        req=urllib.request.Request(url,headers={"Accept":"application/vnd.docker.distribution.manifest.v2+json",
                                               "Authorization":"Bearer "+token})
        try:
            with urllib.request.urlopen(req,timeout=45) as r:
                status[tag]={"http":r.status,"manifest_digest":r.headers["Docker-Content-Digest"]}
        except urllib.error.HTTPError as e:
            status[tag]={"http":e.code,"registry_errors":[v["code"] for v in json.load(e)["errors"]]}
    with jar.open("rb") as fh:identity=hashlib.file_digest(fh,"sha256").hexdigest()
    with out.open("x") as fh:
        json.dump({"status":"PASS","jar_sha256":identity,"registry":status,"cases":cases},fh,indent=2)
        fh.write("\n")


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for key in ("jar","runtime","gef","mask","work","out"):
        parser.add_argument("--"+key,type=lambda p:Path(p).resolve(),required=True)
    run(**vars(parser.parse_args()))
