"""Generation-pinned full readback of the public release and sequence references; individual BAMs stay private."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess as sp
import sys
from original_setup import ARCHIVES,CHR20,save,sha

def verify(task):
    name,path,url,digest=task;assert sha(path)==digest
    uri="gs://fhs-data/joehanes/omicsmatic/references/expansionhunter-denovo/0.9.0/"+name
    prior=sp.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],capture_output=True,text=True)
    if prior.returncode:sp.run(["gcloud","storage","cp","--if-generation-match=0",path,uri],check=True)
    meta=json.loads(sp.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    obj=uri+"#"+str(meta["generation"])
    with sp.Popen(["gcloud","storage","cat",obj],stdout=sp.PIPE) as p:
        read=hashlib.file_digest(p.stdout,"sha256").hexdigest();assert p.wait()==0
    assert read==digest and path.stat().st_size==int(meta["size"])
    return dict(source=url,object=uri,generation=str(meta["generation"]),bytes=int(meta["size"]),sha256=read,crc32c=meta.get("crc32c_hash") or meta.get("crc32c"),fully_reread=True,restore=["gcloud","storage","cp",obj,name])
def main(r):
    tasks=[(n,r/n,u,h) for n,(u,h) in ARCHIVES.items()]
    tasks.append(("hg19.chr20.fa.gz",r/"references/chr20.fa.gz",CHR20,"f15c27115a944c1a3cdc6fd2758daa1b12ef293a25f0cea56e899cebce9f6b82"))
    with ThreadPoolExecutor(3) as pool:data=list(pool.map(verify,tasks))
    save(r/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=data,scope="Tagged source, unmodified binary distribution and complete UCSC hg19 chr20 FASTA, whose uppercase sequence MD5 matches the selected hs37d5 BAM dictionary."))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
