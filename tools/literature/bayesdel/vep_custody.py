"""Preserve versioned public references and privately verify original VEP score products."""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tarfile

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def save(path,data):
    path.write_text(json.dumps(data,indent=2)+"\n")

def record(work,runtime):
    result=json.loads((work/"verified/UPSTREAM-COMPARISON.json").read_text())
    assert result["status"]=="PASS"
    refs=work/"references"
    entries=[]
    for f in json.loads((refs/"sources.json").read_text())["files"]:
        file=refs/f["name"]
        assert sha(file)==f["sha256"] and file.stat().st_size==f["bytes"]
        uri="gs://fhs-data/joehanes/omicsmatic/references/bayesdel/vep115-grch37/"+f["name"]
        p=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(file),uri],capture_output=True,text=True)
        if p.returncode and not any(k in p.stderr.lower() for k in ("412","precondition","conditionnotmet")):raise ValueError(p.stderr)
        meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        gen=str(meta["generation"]); pin=uri+"#"+gen
        with subprocess.Popen(["gcloud","storage","cat",pin],stdout=subprocess.PIPE) as cat:
            digest=hashlib.file_digest(cat.stdout,"sha256").hexdigest()
            assert cat.wait()==0 and digest==f["sha256"] and int(meta["size"])==f["bytes"]
        entries.append(dict(**f,uri=uri,generation=gen,full_readback=True,restore=["gcloud","storage","cp",pin,f["name"]]))
    save(work/"UPSTREAM-REFERENCES.json",dict(status="PASS",references=entries))
    packages=[]
    for p in sorted((runtime/"conda-meta").glob("*.json")):
        x=json.loads(p.read_text())
        assert x["url"].startswith(("https://conda.anaconda.org/bioconda/","https://conda.anaconda.org/conda-forge/"))
        packages.append({k:x[k] for k in ("url","sha256","md5")})
    save(work/"VEP-ENVIRONMENT.json",dict(status="PASS",platform="linux-64",packages=packages,vep="115.2",
                                micromamba=json.loads((work/"mamba-source.json").read_text())))
    vault=Path.home()/".local/share/omicsmatic/bayesdel/vep"
    vault.mkdir(mode=0o700,parents=True,exist_ok=True)
    names=["direct/variants.vcf"]
    for model in ("addAF","noAF"):
        names+=["direct/gff-"+model+".vcf","verified/"+model+"/annotated.vcf","verified/"+model+"/annotations.tsv"]
    digests={n:sha(work/n) for n in names}
    archive=vault/("paired-scores-"+result["jar_sha256"][:16]+".tar.gz")
    if not archive.exists():
        stage=vault/(archive.name+"."+str(os.getpid())+".partial")
        try:
            with tarfile.open(stage,"x:gz") as tar:
                for n in names:tar.add(work/n,arcname=n,recursive=False)
            stage.chmod(0o600);os.link(stage,archive)
        finally:stage.unlink(missing_ok=True)
    with tarfile.open(archive,"r:gz") as tar:
        assert tar.getnames()==names
        for item in tar:
            with tar.extractfile(item) as src:assert hashlib.file_digest(src,"sha256").hexdigest()==digests[item.name]
    save(work/"UPSTREAM-RETENTION.json",dict(status="PASS",jar_sha256=result["jar_sha256"],
        private_archive="$HOME/"+str(archive.relative_to(Path.home())),bytes=archive.stat().st_size,sha256=sha(archive),
        members=len(digests),all_members_reread=True,member_sha256=digests,
        scope="Input VCF, direct and packaged VEP annotated VCFs, and transcript score tables."))
    print(len(entries),"immutable public objects,",len(packages),"runtime dependencies,",len(digests),"private readbacks")

if __name__=="__main__":
    record(Path(sys.argv[1]).resolve(),Path(sys.argv[2]).resolve())
