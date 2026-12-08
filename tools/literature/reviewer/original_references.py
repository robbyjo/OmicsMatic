"""Archive and fully reread the tagged software, frozen example outputs and their input fixtures."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import os
import subprocess as sp
import sys
from original_inputs import RELEASE,save,sha
def archive(arg):
    n,p,url,h=arg;assert sha(p)==h
    uri="gs://fhs-data/joehanes/omicsmatic/references/reviewer/0.2.7/"+n
    info=sp.run(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True,capture_output=True)
    if info.returncode:sp.run(["gcloud","storage","cp","--if-generation-match=0",p,uri],check=True)
    meta=json.loads(sp.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]));key=uri+"#"+str(meta["generation"])
    with sp.Popen(["gcloud","storage","cat",key],stdout=sp.PIPE) as proc:
        digest=hashlib.file_digest(proc.stdout,"sha256").hexdigest();assert proc.wait()==0 and digest==h
    assert int(meta["size"])==p.stat().st_size
    return dict(source=url,object=uri,generation=str(meta["generation"]),sha256=digest,bytes=p.stat().st_size,crc32c=meta.get("crc32c_hash") or meta.get("crc32c"),fully_reread=True,restore=["gcloud","storage","cp",key,n])
def main(r):
    with ThreadPoolExecutor(2) as pool:refs=list(pool.map(archive,[(n,r/"release"/n,u,h) for n,(u,h) in RELEASE.items()]))
    chroms=[x for x in json.loads((r/"EH5-references.json").read_text())["references"] if x["object"].endswith(".fa.gz")]
    assert len(chroms)==4
    for c in chroms:assert sha(r/"references"/c["object"].split("/")[-1])==c["sha256"]
    save(r/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=refs,existing_chromosome_generations=chroms,scope="Complete 0.2.7 distribution, including 13 tagged test BAMlets, reference FASTA, catalog, VCFs and deposited figures. Four HG002 reference chromosomes were restored from the separately verified ExpansionHunter GCS generations."))
if __name__=="__main__":
    os.umask(0o077);main(Path(sys.argv[1]).resolve())
