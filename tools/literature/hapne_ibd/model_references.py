"""Store and re-read pinned public 1000 Genomes arm inputs; reuse the prior map and panel."""
import argparse, hashlib, json, subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def digest(path):
    with path.open("rb") as handle:return hashlib.file_digest(handle,"sha256").hexdigest()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ref",type=Path,required=True);p.add_argument("--output",type=Path,required=True)
    p.add_argument("--prefix",required=True);p.add_argument("--previous",type=Path,required=True)
    a=p.parse_args()
    base="https://1000genomes.s3.amazonaws.com/release/20130502/"
    refs=[]
    for c in (19,21,22):
        for ext in ("vcf.gz","vcf.gz.tbi"):
            refs.append((f"chr{c}."+ext,base+f"ALL.chr{c}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes."+ext,None))
    prior=json.loads(a.previous.read_bytes())
    refs.extend([("samples.panel",prior["panel.tsv"]["source"],prior["panel.tsv"]),
                 ("map.zip",prior["map-archive.zip"]["source"],prior["map-archive.zip"])])
    def stage(ref):
        filename,url,old=ref;path=a.ref/filename
        size=path.stat().st_size;sha=digest(path)
        if old:
            assert old["bytes"]==size and old["sha256"]==sha
            uri=old["uri"];gen=str(old["generation"])
        else:
            uri=a.prefix.rstrip("/")+"/"+sha[:16]+"/"+filename
            cmd=["gcloud","storage","objects","describe",uri,"--format=value(generation)"]
            r=subprocess.run(cmd,capture_output=True,text=True)
            if r.returncode!=0:
                if "not found" not in r.stderr.lower() and "404" not in r.stderr:
                    raise RuntimeError(r.stderr)
                subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],check=True)
            gen=subprocess.check_output(cmd,text=True).strip()
            assert gen.isdigit()
        rec=hashlib.sha256();read=0
        with subprocess.Popen(["gcloud","storage","cat",f"{uri}#{gen}"],stdout=subprocess.PIPE) as proc:
            for block in iter(lambda:proc.stdout.read(1024*1024),b""):
                rec.update(block);read+=len(block)
            assert proc.wait()==0
        assert rec.hexdigest()==sha and read==size
        return dict(file=filename,upstream=url,source_sha256=sha,bytes=size,uri=uri,generation=gen,
                    full_generation_readback=True,restore=["gcloud","storage","cp",f"{uri}#{gen}",filename])
    with ThreadPoolExecutor(max_workers=3) as pool:records=list(pool.map(stage,refs))
    a.output.write_text(json.dumps(dict(status="PASS",references=records,generations=len(records),
                                        full_readback_bytes=sum(r["bytes"] for r in records)),indent=2)+"\n")
if __name__=="__main__":main()
