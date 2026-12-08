"""Store reusable original-software and genetic map objects with generation-qualified full readback."""
import hashlib
import json
from pathlib import Path
import subprocess as sp
import sys
from concurrent.futures import ThreadPoolExecutor
from original_runtime import OLD,BASE,save,sha

def publish(item):
    p,url=item
    uri="gs://fhs-data/joehanes/omicsmatic/references/numbat/1.4.2/"+p.name
    found=sp.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True,capture_output=True)
    if found.returncode:
        sp.run(["gcloud","storage","cp","--if-generation-match=0",p,uri],check=True)
    meta=json.loads(sp.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    key=uri+"#"+str(meta["generation"])
    with sp.Popen(["gcloud","storage","cat",key],stdout=sp.PIPE) as proc:
        h=hashlib.file_digest(proc.stdout,"sha256").hexdigest()
        assert proc.wait()==0 and h==sha(p)
    assert int(meta["size"])==p.stat().st_size
    return dict(source=url,object=uri,generation=str(meta["generation"]),bytes=int(meta["size"]),sha256=h,
        crc32c=meta.get("crc32c_hash") or meta.get("crc32c"),fully_reread=True,restore=["gcloud","storage","cp",key,p.name])
def main(r):
    rt=json.loads((r/"ORIGINAL-RUNTIME.json").read_text())
    refs=[(r/"refs"/n,url) for n,url in rt["sources"].items()]
    refs += [(r/"data/genetic_map_hg38.rda",BASE+"genetic_map_hg38.rda"),
             (r/"refs/linux-64.explicit","Exact conda dependency URLs and checksums from the verified installed user prefix")]
    with ThreadPoolExecutor(3) as ex:result=list(ex.map(publish,refs))
    save(r/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=result,scope="Original tagged software source, CRAN package, compiled Bioconda artifact, complete explicit Linux dependency lock and reusable human GRCh38 map. The measured tumor inputs and inferred results stay in private research storage."))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
