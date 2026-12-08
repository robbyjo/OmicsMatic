"""Read back the original software, tagged bundled fixtures and exact Ensembl references from GCS."""
import concurrent.futures,hashlib,json,subprocess,sys
from pathlib import Path
from original_runtime import PINS,sha,save
from original_yeast import URLS

def main(r):
 table=[(r/e[5],"https://codeload.github.com/"+e[2]+"/tar.gz/"+e[3],e[3]) for e in PINS]
 table += [(r/"yeast-refs"/name,URLS[name],"Ensembl release 113 / S288C R64-1-1") for name in ("annotation.gtf.gz","genome.fa.gz")]
 def store(rec):
  p,url,version=rec
  remote="gs://fhs-data/joehanes/omicsmatic/references/ribowaltz/original-2.0/"+p.name
  cmd=["gcloud","storage","objects","describe",remote]
  if subprocess.run(cmd+["--format=value(generation)"],capture_output=True).returncode:
   subprocess.run(["gcloud","storage","cp","--if-generation-match=0",p,remote],check=True)
  meta=json.loads(subprocess.check_output(cmd+["--format=json"]));key=remote+"#"+str(meta["generation"])
  with subprocess.Popen(["gcloud","storage","cat",key],stdout=subprocess.PIPE) as read:
   h=hashlib.file_digest(read.stdout,"sha256").hexdigest();assert read.wait()==0 and h==sha(p)
  assert int(meta["size"])==p.stat().st_size
  return dict(local=p.relative_to(r).as_posix(),source=url,version=version,uri=remote,generation=str(meta["generation"]),
        crc32c=meta.get("crc32c_hash") or meta["crc32c"],sha256=h,bytes=p.stat().st_size,fully_reread=True,restore=["gcloud","storage","cp",key,p.name])
 with concurrent.futures.ThreadPoolExecutor(2) as pool:items=list(pool.map(store,table))
 save(r/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=items))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
