"""Register the unmodified public P190 sources or fully reread existing generation pins."""
import argparse
import hashlib
import json
import subprocess
from pathlib import Path

PMC="https://pmc-oa-opendata.s3.amazonaws.com/PMC12626415.2/"
GIT="https://api.bitbucket.org/2.0/repositories/majiqtl/majiqtl/src/624e75ac6f8a7796b4891bca5e79ae95709314c0/"
GTEX="gs://adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_sQTL.tar"
PUBLIC={
    "gtex_v8_sqtl_chr22_norm.gene.txt.gz":GIT+"data/example/output/gtex_v8_sqtl_chr22_norm.gene.txt.gz",
    "P190.pdf":PMC+"PMC12626415.2.pdf","supplement.pdf":PMC+"mmc1.pdf",
    "GTEx_Analysis_v8_sQTL.tar":GTEX.replace("gs://","https://storage.googleapis.com/")}

def digest(stream):
    h=hashlib.sha256()
    size=0
    for b in iter(lambda:stream.read(4<<20),b""):
        h.update(b);size+=len(b)
    return size,h.hexdigest()

def readback(r):
    with subprocess.Popen(["gcloud","storage","cat",r["uri"]+"#"+r["generation"]],stdout=subprocess.PIPE) as proc:
        actual=digest(proc.stdout)
        proc.stdout.close()
        if proc.wait() or actual!=(r["bytes"],r["sha256"]): raise ValueError("Readback differs: "+r["name"])

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw",type=Path,required=True)
    ap.add_argument("--manifest",type=Path,required=True)
    ap.add_argument("--register",action="store_true")
    args=ap.parse_args()
    if not args.register:
        for record in json.loads(args.manifest.read_text())["objects"]: readback(record)
        return
    records=[]
    for name,source in PUBLIC.items():
        f=args.raw/name
        with f.open("rb") as handle:size,sha=digest(handle)
        if name=="GTEx_Analysis_v8_sQTL.tar":
            uri=GTEX
            gen="1675875501068522"
        else:
            uri="gs://fhs-data/joehanes/omicsmatic/references/majiqtl/P190/"+sha[:16]+"/"+name
            d=["gcloud","storage","objects","describe",uri,"--format=value(generation)"]
            r=subprocess.run(d,capture_output=True,text=True)
            if r.returncode:
                subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(f),uri],check=True)
                gen=subprocess.check_output(d,text=True).strip()
            else:gen=r.stdout.strip()
        if not gen.isdecimal(): raise ValueError("Missing generation")
        record={"name":name,"source":source,"uri":uri,"generation":gen,"bytes":size,"sha256":sha,
                "restore":["gcloud","storage","cp",uri+"#"+gen,"raw/"+name]}
        readback(record)
        record["full_generation_readback"]=True
        records.append(record)
    args.manifest.write_text(json.dumps({"status":"PASS","objects":records,"restore_note":"Run the listed commands in a new study stage with an empty raw directory. Files consist of the public articles and unrestricted aggregate statistics. The official GTEx object is pinned directly in its original source bucket."},indent=2)+"\n")

if __name__=="__main__":main()
