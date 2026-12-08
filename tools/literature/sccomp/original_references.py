"""Retain versioned upstream sccomp source, Stan and explicit Linux dependency references."""
import hashlib
import json
from pathlib import Path
import subprocess as sp
import sys
from concurrent.futures import ThreadPoolExecutor
from original_runtime import save,sha

def publish(item):
    p,source=item
    uri="gs://fhs-data/joehanes/omicsmatic/references/sccomp/2.0.0/"+p.name
    existing=sp.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],capture_output=True,text=True)
    if existing.returncode:
        sp.run(["gcloud","storage","cp","--if-generation-match=0",p,uri],check=True)
    m=json.loads(sp.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    key=uri+"#"+str(m["generation"])
    with sp.Popen(["gcloud","storage","cat",key],stdout=sp.PIPE) as proc:
        digest=hashlib.file_digest(proc.stdout,"sha256").hexdigest()
        assert proc.wait()==0 and digest==sha(p)
    assert int(m["size"])==p.stat().st_size
    return dict(source=source,object=uri,generation=str(m["generation"]),bytes=int(m["size"]),sha256=digest,
        crc32c=m.get("crc32c_hash") or m.get("crc32c"),fully_reread=True,restore=["gcloud","storage","cp",key,p.name])
def main(root):
    x=json.loads((root/"refs/sources.json").read_text())
    with ThreadPoolExecutor(3) as pool:refs=list(pool.map(publish,[(root/"refs"/i["filename"],i["source"]) for i in x]))
    save(root/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=refs,scope="Public Bioconductor sccomp source, CmdStan and R packages, and exact Linux lock. Human observations and fits are retained privately."))
if __name__=="__main__":main(Path(sys.argv[1]))
