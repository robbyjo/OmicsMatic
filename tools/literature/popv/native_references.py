"""Pin the public dependencies used in the mouse classifier comparison."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import urllib.request

root=Path(sys.argv[1]).resolve()
base="gs://fhs-data/joehanes/omicsmatic/references/popv/0.2.2/native-oracles/"


def digest(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()


def record(path):
    name,version=path.name.split("-")[:2]
    metadata=json.load(urllib.request.urlopen("https://pypi.org/pypi/"+name+"/"+version+"/json",timeout=30))
    release=next(x for x in metadata["urls"] if x["filename"]==path.name)
    sha=digest(path);assert sha==release["digests"]["sha256"] and path.stat().st_size==release["size"]
    info=dict(name=name,version=version,filename=path.name,source=release["url"],bytes=path.stat().st_size,sha256=sha)
    if name=="obonet" and version=="0.3.1":return {**info,"used":False}
    obj=base+path.name
    show=["gcloud","storage","objects","describe",obj,"--format=json"]
    if subprocess.run(show,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL).returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",path,obj],check=True)
    meta=json.loads(subprocess.check_output(show))
    pinned=obj+"#"+str(meta["generation"])
    assert int(meta["size"])==info["bytes"]
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==sha and proc.wait()==0
    return {**info,"used":True,"uri":obj,"generation":str(meta["generation"]),
            "crc32c":meta.get("crc32c_hash",meta.get("crc32c")),"full_readback":True,"restore":["gcloud","storage","cp",pinned,path.name]}

with ThreadPoolExecutor(3) as pool:records=list(pool.map(record,sorted((root/"wheels").glob("*.whl"))))
assert len(records)==7 and sum(r["used"] for r in records)==6
result=dict(status="PASS",software=records,scope="Published open-source comparison dependencies for Linux x86-64. The original and review reference inventories identify the mouse data and ontology.")
(root/"NATIVE-REFERENCES.json").write_text(json.dumps(result,indent=2)+"\n")
print("Verified six immutable reference generations and one disposable download")
