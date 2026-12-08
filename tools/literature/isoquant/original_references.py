"""Archive only reusable software and genome references, and verify each immutable object."""
from concurrent.futures import ThreadPoolExecutor
import gzip,hashlib,json,subprocess,sys,shutil
from pathlib import Path
from original_runtime import COMMIT,SOURCE,save,sha
from original_inputs import ENSEMBL,FA,GTF

def main(root):
    refs=root/"references"
    refs.mkdir(exist_ok=True)
    sources=[(root/"isoquant-3.5.0.tar.gz",SOURCE,COMMIT)]
    for name,url,version in (("chr22.fa",FA,"SG-NEx v0.6.0 GRCh38 chromosome 22"),("chr22.gtf",ENSEMBL,"Ensembl GRCh38 release 91 chromosome 22"),
                             ("producer-chr22.gtf",GTF,"SG-NEx composite GTF chromosome 22, duplicate-ID diagnostic")):
        target=refs/(name+".gz")
        with (root/"inputs"/name).open("rb") as src,target.open("wb") as stream,gzip.GzipFile(filename="",fileobj=stream,mode="wb",mtime=0) as dest:
            shutil.copyfileobj(src,dest)
        sources.append((target,url,version))
    def store(record):
        path,url,version=record
        uri="gs://fhs-data/joehanes/omicsmatic/references/isoquant/original-3.5.0/"+path.name
        cmd=["gcloud","storage","objects","describe",uri]
        if subprocess.run(cmd+["--format=value(generation)"],capture_output=True).returncode:
            subprocess.run(["gcloud","storage","cp","--if-generation-match=0",path,uri],check=True)
        meta=json.loads(subprocess.check_output(cmd+["--format=json"]))
        address=uri+"#"+str(meta["generation"])
        with subprocess.Popen(["gcloud","storage","cat",address],stdout=subprocess.PIPE) as proc:
            digest=hashlib.file_digest(proc.stdout,"sha256").hexdigest()
            assert proc.wait()==0 and digest==sha(path)
        assert int(meta["size"])==path.stat().st_size
        return dict(file=path.name,source=url,version=version,uri=uri,generation=str(meta["generation"]),bytes=path.stat().st_size,
                    sha256=digest,crc32c=meta.get("crc32c_hash") or meta.get("crc32c"),fully_reread=True,restore=["gcloud","storage","cp",address,path.name])
    with ThreadPoolExecutor(max_workers=2) as pool:
        records=list(pool.map(store,sources))
    save(root/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=records))

if __name__=="__main__":
    main(Path(sys.argv[1]).resolve())
