"""Freeze and restore GERMLINE2's public phased benchmark and ARGON truth."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

COMMIT="502d2bde29a0f747ecee86d667cfa24c423043a1"
BASE="https://raw.githubusercontent.com/gusevlab/germline2/"+COMMIT+"/example/"
GCS="gs://fhs-data/joehanes/omicsmatic/references/germline2/v1.0/official-benchmark/"
HASHES={
    "SIM.NE_20000.MATCH_FREQ.SHAPEIT.haps":"4020c4f3a1f020acd8dc91f4a30f23593dd7c8cbd2c0361790c5cbc8ac3b1f88",
    "SIM.NE_20000.MATCH_FREQ.SHAPEIT.sample":"3312abf9e7174d85c93ed69430d53c3eb78f29d741959327965ec3d2266cb23b",
    "genMap.1KG.b37.chr1.map":"c6526b52250406287aad0ba326ab19c2e3fe34341a4e575b574a66d48ab34ff8",
    "SIM.NE_20000.MATCH_FREQ.INFERRED.match.TESTED":"2996c99f6e5d3ddb0cb1d4ce84976b33c90fccc411e366f40daa46be409de10c",
    "SIM.NE_20000.TRUE.match":"ad6cc0159e0b78f941d335ab6f1f3961ada3da448ecab5217fe1f6803593d118",
}


def freeze(folder,out):
    objects={}
    for name,expected in HASHES.items():
        local=folder/name
        if not local.exists():
            with urllib.request.urlopen(BASE+name,timeout=90) as src,local.open("xb") as dst:
                dst.write(src.read())
        data=local.read_bytes()
        if hashlib.sha256(data).hexdigest()!=expected:
            raise ValueError("Source digest differs for "+name)
        uri=GCS+name
        put=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(local),uri],capture_output=True,text=True)
        if put.returncode and "412" not in put.stderr and "precondition" not in put.stderr.lower():
            raise RuntimeError(put.stderr)
        m=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        generation=str(m["generation"])
        if int(m["size"])!=len(data) or subprocess.check_output(["gcloud","storage","cat",uri+"#"+generation])!=data:
            raise ValueError("Full generation differs for "+name)
        objects[name]=dict(source=BASE+name,uri=uri,generation=generation,bytes=len(data),sha256=expected,
                           crc32c=m.get("crc32c_hash",m.get("crc32c")),full_generation_readback=True)
    with out.open("x") as f:
        json.dump(dict(release="v1.0",commit=COMMIT,objects=objects),f,indent=2)
        f.write("\n")


def restore(folder,manifest):
    objects=json.loads(manifest.read_bytes())["objects"]
    if set(objects)!=set(HASHES):
        raise ValueError("Unexpected reference inventory")
    for name,obj in objects.items():
        if obj["uri"]!=GCS+name or obj["sha256"]!=HASHES[name] or not str(obj["generation"]).isdigit():
            raise ValueError("Invalid recovery record")
        data=subprocess.check_output(["gcloud","storage","cat",obj["uri"]+"#"+str(obj["generation"])])
        if len(data)!=obj["bytes"] or hashlib.sha256(data).hexdigest()!=HASHES[name]:
            raise ValueError("Generation readback differs for "+name)
        target=folder/name
        if target.exists():
            if target.read_bytes()!=data:
                raise FileExistsError(target)
        else:
            with target.open("xb") as f:
                f.write(data)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("operation",choices=["freeze","restore"])
    p.add_argument("folder",type=Path)
    p.add_argument("manifest",type=Path)
    a=p.parse_args()
    a.folder.mkdir(parents=True,exist_ok=True)
    (freeze if a.operation=="freeze" else restore)(a.folder,a.manifest)
