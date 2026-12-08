"""Publish reusable vendor software and four exact NCBI reference chromosomes, then stream-read their generations."""
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess as sp
import sys
from original_setup import ARCHIVES, CHROMS, REFERENCE, save, sha

def main():
    root=Path(sys.argv[1]).resolve();refs=root/"references"
    source={name:(root/name,url,digest) for name,(url,digest) in ARCHIVES.items()}
    for c in CHROMS:
        src=refs/(c+".analysis.fa.gz");canonical=refs/(c+".canonical.fa.gz")
        with gzip.open(src,"rb") as data,canonical.open("wb") as out,gzip.GzipFile(filename="",fileobj=out,mode="wb",compresslevel=4,mtime=0) as gz:
            shutil.copyfileobj(data,gz,1024*1024)
        source[c+".fa.gz"]=(canonical,REFERENCE+"#"+c,sha(canonical))
    verified=[]
    for name,(path,url,digest) in source.items():
        assert sha(path)==digest
        uri="gs://fhs-data/joehanes/omicsmatic/references/expansionhunter/5.0.0/"+name
        status=sp.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],capture_output=True,text=True)
        if status.returncode:sp.run(["gcloud","storage","cp","--if-generation-match=0",path,uri],check=True)
        d=json.loads(sp.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        obj=uri+"#"+str(d["generation"])
        with sp.Popen(["gcloud","storage","cat",obj],stdout=sp.PIPE) as p:
            recovered=hashlib.file_digest(p.stdout,"sha256").hexdigest(); assert p.wait()==0
        assert recovered==digest and path.stat().st_size==int(d["size"])
        verified.append(dict(source=url,object=uri,generation=str(d["generation"]),bytes=int(d["size"]),sha256=digest,
                             crc32c=d.get("crc32c_hash") or d.get("crc32c"),fully_reread=True,restore=["gcloud","storage","cp",obj,name]))
    save(root/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=verified,
         reference_scope="Complete Illumina tagged source and Linux binary distribution, and four complete chromosomes extracted from the NCBI no-alt plus hs38d1 analysis set used to align the GIAB data. Per-sample source/benchmark extracts are retained privately."))
if __name__=="__main__":main()
