"""Keep versioned copies of the licensed public mouse source and software, with full readback."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import sys

def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def save(p,j):
    p.write_text(json.dumps(j,indent=2)+"\n")

def publish(item):
    path,upstream=item
    uri="gs://fhs-data/joehanes/omicsmatic/references/spage/"+path.name
    probe=subprocess.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],capture_output=True)
    if probe.returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",path,uri],check=True)
    obj=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    key=uri+"#"+str(obj["generation"])
    with subprocess.Popen(["gcloud","storage","cat",key],stdout=subprocess.PIPE) as child:
        digest=hashlib.file_digest(child.stdout,"sha256").hexdigest()
        assert child.wait()==0 and digest==sha(path)
    assert int(obj["size"])==path.stat().st_size
    return dict(source=upstream,object=uri,generation=str(obj["generation"]),bytes=int(obj["size"]),sha256=digest,
        crc32c=obj.get("crc32c_hash") or obj.get("crc32c"),fully_reread=True,restore=["gcloud","storage","cp",key,path.name])

def main(d):
    z=json.loads((d/"zenodo.json").read_text());f=z["files"][0];arc=d/"SpaGE-Datasets.zip"
    assert z["metadata"]["license"]["id"]=="cc-by-4.0" and f["size"]==arc.stat().st_size
    with arc.open("rb") as inp:assert "md5:"+hashlib.file_digest(inp,"md5").hexdigest()==f["checksum"]
    files=[(arc,f["links"]["self"])]
    for pin in ["edd0fb7086eca791c6589020893eb4f034b195c7","7533cbf2275c3049561e8a17b9f7866e0e324743"]:
        src=d/("SpaGE-"+pin+".tar.gz")
        with src.open("wb") as out:
            subprocess.run(["git","-C",d/"source","archive","--format=tar.gz","--prefix=SpaGE-source/",pin],check=True,stdout=out)
        files.append((src,"https://github.com/tabdelaal/SpaGE/tree/"+pin))
    with ThreadPoolExecutor(3) as pool:refs=list(pool.map(publish,files))
    save(d/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=refs,source_release_md5=f["checksum"],license="Software MIT; Zenodo mouse data CC BY 4.0"))
if __name__=="__main__":main(Path(sys.argv[1]))
