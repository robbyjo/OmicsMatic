"""Checksum, store and fully read back the original P141 aggregate archives and supplementary publications."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import urllib.request

STORE="gs://fhs-data/joehanes/omicsmatic/references/rareeffect/P141/"
PUB="https://pmc-oa-opendata.s3.amazonaws.com/PMC13553284.1/"
ZEN="https://zenodo.org/api/records/20935280/files/"
SOURCES={
 "RareEffect_effect_size.zip":("2910a9f28207108e4d3f76670252067ef1374f38e6407e6785379a9eb7a8d2e6",7497264),
 "RareEffect_h2.zip":("dd0f679f5995c6cfaba3760d3c832752bac8d2cdac58cab55c921ec88d31f4ac",123532),
 "PMC13553284.1.pdf":("02478d0c7394181581156a982d4c75a67e0cc14f4080556fb09c3161948b4e48",2567619),
 "41588_2026_2705_MOESM1_ESM.pdf":("f0fce73b1e31cb7b3d38d60a7467061189258d8ad47cebd8a49e0d5f01326fd0",14467930),
 "41588_2026_2705_MOESM4_ESM.xlsx":("348e7beb0d151eac2af7128b9488a3115fae1c381240a4ed795858bb4be916f8",695954)}


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def archive(path, source, expected, size, prefix=STORE):
    assert path.stat().st_size==size and digest(path)==expected
    uri=prefix+path.name
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(path),uri],capture_output=True,text=True)
    if cp.returncode and not any(v in cp.stderr.lower() for v in ["412","precondition","conditionnotmet"]):
        raise RuntimeError(cp.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    generation=str(meta["generation"])
    assert int(meta["size"])==size
    full=uri+"#"+generation
    with subprocess.Popen(["gcloud","storage","cat",full],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==expected and proc.wait()==0
    return dict(name=path.name,source=source,bytes=size,sha256=expected,uri=uri,generation=generation,
        crc32c=meta.get("crc32c_hash",meta.get("crc32c")),full_generation_readback=True,restore=["gcloud","storage","cp",full,path.name])


def run(root,name):
    path=root/name
    sha,size=SOURCES[name]
    url=ZEN+name+"/content" if name.endswith(".zip") else PUB+name
    if not path.exists():
        with urllib.request.urlopen(url,timeout=120) as response:
            payload=response.read()
        assert len(payload)==size and hashlib.sha256(payload).hexdigest()==sha
        path.write_bytes(payload)
    return archive(path,url,sha,size)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    with ThreadPoolExecutor(3) as pool:
        refs=list(pool.map(lambda n:run(a.root,n),SOURCES))
    out=dict(status="PASS",complete_generation_readback=True,bytes=sum(r["bytes"] for r in refs),
             author_result_deposit="10.5281/zenodo.20935280",author_result_license="CC BY 4.0",
             article="Nam et al., Nature Genetics (2026), 10.1038/s41588-026-02705-9",references=refs)
    (a.root/"STUDY-REFERENCES.json").write_text(json.dumps(out,indent=2)+"\n")
