"""Archive and completely reread immutable public human reference and STAR aligner distributions."""
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,subprocess,sys
from pathlib import Path
from original_ctat import NAME,URL,MD5

def digest(file,method="sha256"):
    with file.open("rb") as stream:return hashlib.file_digest(stream,method).hexdigest()
def save(p,obj):p.write_text(json.dumps(obj,indent=2,sort_keys=True)+"\n")

def store(r,record):
    name,url,version=record
    p=r/name
    hashval=digest(p)
    if name==NAME:assert digest(p,"md5")==MD5
    obj="gs://fhs-data/joehanes/omicsmatic/references/star-fusion/1.10.1/"+name
    cmd=["gcloud","storage","objects","describe",obj]
    if subprocess.run(cmd+["--format=value(generation)"],capture_output=True).returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(p),obj],check=True)
    meta=json.loads(subprocess.check_output(cmd+["--format=json"]))
    uri=obj+"#"+str(meta["generation"])
    with subprocess.Popen(["gcloud","storage","cat",uri],stdout=subprocess.PIPE) as reader:
        assert hashlib.file_digest(reader.stdout,"sha256").hexdigest()==hashval and reader.wait()==0
    assert int(meta["size"])==p.stat().st_size
    return dict(file=name,source=url,version=version,uri=obj,generation=str(meta["generation"]),bytes=p.stat().st_size,
         sha256=hashval,crc32c=meta.get("crc32c_hash") or meta.get("crc32c"),source_md5=MD5 if name==NAME else None,
         fully_reread=True,restore=["gcloud","storage","cp",uri,name])
def main(r):
    records=[(NAME,URL,"official CTAT GRCh37 GENCODE19 March 1 2021 plug-and-play"),("STAR-2.7.8a.tar.gz","https://codeload.github.com/alexdobin/STAR/tar.gz/refs/tags/2.7.8a","STAR 2.7.8a")]
    with ThreadPoolExecutor(max_workers=2) as pool:
        result=list(pool.map(lambda x:store(r,x),records))
    save(r/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=result))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
