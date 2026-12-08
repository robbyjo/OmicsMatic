"""Restore two measured GRCh37 male X intervals and archive verified, reusable input generations."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

ROOT=Path("/tmp/omicsmatic-angsd-original-20261208")
TAG="fe3546fd4a8cb1f7462799b38b0aac620ca40fe0"
GCS="gs://fhs-data/joehanes/omicsmatic/references/angsd/"
REGION="X:20000001-21000000"
SAMPLES={"HG00096":("GBR","20120522"),"NA12889":("CEU","20130415")}
PANEL="https://1000genomes.s3.amazonaws.com/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"
def sha(path):
    with path.open("rb") as src:
        return hashlib.file_digest(src,"sha256").hexdigest()

def bam_url(id_):
    pop,date=SAMPLES[id_]
    return f"https://1000genomes.s3.amazonaws.com/phase3/data/{id_}/alignment/{id_}.mapped.ILLUMINA.bwa.{pop}.low_coverage.{date}.bam"

def register(path,uri,source):
    digest=sha(path)
    put=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if put.returncode and b"412" not in put.stdout:
        raise RuntimeError(put.stdout.decode())
    info=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    assert int(info["size"])==path.stat().st_size
    pinned=uri+"#"+str(info["generation"])
    with subprocess.Popen(["gcloud","storage","cat",pinned],stdout=subprocess.PIPE) as cloud:
        assert hashlib.file_digest(cloud.stdout,"sha256").hexdigest()==digest and cloud.wait()==0
    return dict(source=source,sha256=digest,bytes=path.stat().st_size,generation=pinned,full_readback=True)

def main(prepare):
    refs=ROOT/"references"
    refs.mkdir(exist_ok=True)
    resources=ROOT/"runtime/0.935/RES"
    result={}
    for name in ("HapMapChrX.gz","chrX.unique.gz","map100.chrX.gz","hapMapCeuXlift.map.gz"):
        result["RES/"+name]=register(resources/name,GCS+"upstream/"+TAG+"/"+name,
            "https://raw.githubusercontent.com/ANGSD/angsd/"+TAG+"/RES/"+name)
    rows=urllib.request.urlopen(PANEL,timeout=45).read().decode().splitlines()
    for id_,(pop,date) in SAMPLES.items():
        population=[r.split() for r in rows if r.startswith(id_+"\t")]
        assert population==[[id_,pop,"EUR","male"]]
        url=bam_url(id_)
        headers={}
        for suffix in ("",".bai"):
            with urllib.request.urlopen(urllib.request.Request(url+suffix,method="HEAD"),timeout=45) as response:
                headers[suffix]={"bytes":int(response.headers["content-length"]),"etag":response.headers["etag"]}
        bam=refs/(id_+".bam")
        index=refs/(id_+".source.bai")
        if prepare and not bam.exists():
            subprocess.run(["curl","-fsSL",url+".bai","-o",str(index)],check=True)
            subprocess.run(["samtools","view","--no-PG","-b","-o",str(bam),"-X",url,str(index),REGION],check=True)
            subprocess.run(["samtools","index",str(bam)],check=True)
        assert index.stat().st_size==headers[".bai"]["bytes"]
        subprocess.run(["samtools","quickcheck","-v",str(bam)],check=True)
        count=int(subprocess.check_output(["samtools","view","-c",str(bam)]))
        assert count>1000
        for path in (bam,Path(str(bam)+".bai")):
            result[path.name]=register(path,GCS+"1000g/grch37-X-20000001-21000000/"+path.name,
                dict(source_bam=url,source_index=url+".bai",source_metadata=headers,source_index_sha256=sha(index),
                     region=REGION,sample=id_,sex="male",population=pop,panel=PANEL,alignments=count,
                     extraction="samtools view --no-PG -b -o OUT.bam -X SOURCE.bam SOURCE.bai X:20000001-21000000; samtools index OUT.bam"))
    with (ROOT/"ORIGINAL-REFERENCE.json").open("x") as out:
        json.dump(dict(status="PASS",objects=result,restore="Download each generation with gcloud storage cp, then verify the recorded SHA-256."),out,indent=2)
        out.write("\n")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--prepare",action="store_true")
    main(p.parse_args().prepare)
