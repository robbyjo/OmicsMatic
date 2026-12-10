"""Restore only public variant positions and frequencies for the P023 annotation fraction benchmark."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import subprocess
import urllib.request

MANIFEST = "https://raw.githubusercontent.com/robbyjo/OmicsMatic/454983da798be98b1662b7b31ec2a87f56eda455/docs/literature/cellect/ORIGINAL-REFERENCES.json"
FREQ = "https://zenodo.org/api/records/10515792/files/1000G_Phase3_frq.tgz/content"
PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/macs3-hmmratac/p023-ldsc-v1/"
K562 = "data/LDSC/bed/K562_ATAC_ENCODE_forUse.hg19.bed"

def hash_file(path, alg="sha256"):
    with path.open("rb") as stream: return hashlib.file_digest(stream, alg).hexdigest()

def archive(path,source):
    uri=PREFIX+path.name
    subprocess.run(["gcloud","storage","cp","--no-clobber",str(path),uri],check=True)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    exact=uri+"#"+str(meta["generation"]); size=0; h=hashlib.sha256()
    with subprocess.Popen(["gcloud","storage","cat",exact],stdout=subprocess.PIPE) as proc:
        while block:=proc.stdout.read(8<<20):size+=len(block);h.update(block)
        if proc.wait():raise RuntimeError("Could not restore "+exact)
    assert size==int(meta["size"])==path.stat().st_size and h.hexdigest()==hash_file(path)
    return dict(file=path.name,source=source,bytes=size,sha256=h.hexdigest(),generation=meta["generation"],exact_object=exact,crc32c=meta["crc32c_hash"],restore=["gcloud","storage","cp",exact,path.name])

def prepare(stage):
    import runpy
    folder=stage/"ldsc-reference";folder.mkdir(exist_ok=True)
    cached=stage/"cellect-original-references.json"
    b=cached.read_bytes() if cached.is_file() else urllib.request.urlopen(MANIFEST,timeout=30).read()
    assert hashlib.sha256(b).hexdigest()=="f2625f369b2f8a3fcb60996f162c492933215749777ff49ffa0d9824e56da2a0"
    refs=json.loads(b)
    bims=[o for o in refs["files"] if re.search(r"/1000G[.]EUR[.]QC[.]([0-9]+)[.]bim$",o["path"])]
    assert len(bims)==22
    def recover(o):
        filename=o["path"].split("/")[-1];dst=folder/filename;exact=o["uri"]+"#"+str(o["generation"])
        if not dst.exists():subprocess.run(["gcloud","storage","cp",exact,str(dst)],check=True)
        assert dst.stat().st_size==o["bytes"] and hash_file(dst)==o["sha256"]
        return dict(file=filename,exact_object=exact,bytes=o["bytes"],sha256=o["sha256"],source=o["source_url"],restore=["gcloud","storage","cp",exact,filename])
    with ThreadPoolExecutor(4) as pool:objects=list(pool.map(recover,bims))
    freq=folder/"1000G_Phase3_frq.tgz"
    if not freq.exists():urllib.request.urlretrieve(FREQ,freq)
    assert freq.stat().st_size==85939688 and hash_file(freq,"md5")=="ac29686ffd5b6378789857a522ebca77"
    objects.append(archive(freq,FREQ))
    import os, zipfile
    os.chdir(stage)
    reader=runpy.run_path(str(Path(__file__).with_name("study_zenodo.py").resolve()))
    with zipfile.ZipFile(reader["store"]) as z:raw=z.read(K562)
    dst=folder/"K562_ATAC_ENCODE_forUse.hg19.bed";dst.write_bytes(raw)
    objects.append(archive(dst,"https://doi.org/10.5281/zenodo.17174974#"+K562))
    report=dict(status="PASS",source_manifest=MANIFEST,source_manifest_sha256=hashlib.sha256(b).hexdigest(),
                scope="Public reference BIM and aggregate population allele frequencies, and authors' released K562 comparison annotation.",objects=objects,all_full_generations_verified=True)
    (stage/"STUDY-LDSC-REFERENCES.json").write_text(json.dumps(report,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);a=p.parse_args();prepare(a.stage.resolve())
