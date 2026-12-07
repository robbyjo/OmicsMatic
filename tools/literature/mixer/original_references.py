"""Restore or mirror MiXeR's GPL reference release and public upstream benchmark inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import subprocess
import requests

REV = "4960c85cb2a43e499b616dc16178becfe48203f8"
RAW = "https://raw.githubusercontent.com/comorment/mixer/" + REV + "/"
MEDIA = "https://media.githubusercontent.com/media/comorment/mixer/" + REV + "/"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/mixer/original-v1/"
PATHS = ["reference/hapgen/chr21." + ext for ext in ("bed","bim","fam")] + [
    "reference/ldsc/1000G_EUR_Phase3_plink/" + n for n in
    ("1000G.EUR.QC.21.run4.ld","1000G.EUR.QC.21.bim","1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep1.snps","1000G.EUR.QC.prune_maf0p05_rand2M_r2p8.rep2.snps")] + [
    "usecases/mixer_real/SCZ_and_INT.fit.csv","usecases/mixer_real/SCZ_vs_INT.csv",
    "usecases/mixer_simu/MIXER_SIMU.job","usecases/mixer_real/MIXER_REAL.job","usecases/mixer_simu.md",
    "usecases/mixer_real.md","CHANGELOG.md","LICENSE"]


SOFTWARE = "https://raw.githubusercontent.com/precimed/mixer/ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b/"
SUPPLEMENT = ["usecases/mixer_simu/mixer_simu_partial.png","software/LICENSE","software/precimed/mixer.py",
              "software/precimed/mixer_figures.py"] + ["software/precimed/mixer/" + n for n in
              ("__init__.py","cli.py","figures.py","libbgmg.py","make_extract_snps_files.py","utils.py")]


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def handle(name, folder, mirror):
    target=folder/name
    target.parent.mkdir(exist_ok=True,parents=True)
    origin=SOFTWARE+name[len("software/"):] if name.startswith("software/") else RAW+name
    r=requests.get(origin,timeout=90)
    r.raise_for_status()
    is_pointer=r.content.startswith(b"version https://git-lfs.github.com/spec/v1\n")
    if is_pointer:
        expected=re.search(r"oid sha256:([0-9a-f]{64})",r.text).group(1)
        size=int(re.search(r"size (\d+)",r.text).group(1))
        url=MEDIA+name
    else:
        expected=hashlib.sha256(r.content).hexdigest()
        size=len(r.content)
        url=origin
    if not target.exists():
        tmp=target.with_name(target.name+".part")
        with requests.get(url,stream=True,timeout=(30,160)) as stream:
            stream.raise_for_status()
            with tmp.open("wb") as f:
                for chunk in stream.iter_content(2**20): f.write(chunk)
        if tmp.stat().st_size!=size or digest(tmp)!=expected: raise RuntimeError("Incomplete upstream download: "+name)
        tmp.rename(target)
    if target.stat().st_size!=size or digest(target)!=expected: raise ValueError("Source digest mismatch: "+name)
    record=dict(source=url,path=name,bytes=size,sha256=expected,git_lfs=is_pointer)
    if mirror:
        uri=GCS+name
        cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(target),uri],capture_output=True,text=True)
        if cp.returncode and not any(s in cp.stderr for s in ("412","conditionNotMet","precondition")):raise RuntimeError(cp.stderr)
        metadata=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
        gen=str(metadata["generation"]);crc=metadata.get("crc32c_hash",metadata.get("crc32c"))
        if int(metadata["size"])!=size or not crc:raise ValueError("Incorrect GCS file metadata")
        with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as verify:
            got=hashlib.file_digest(verify.stdout,"sha256").hexdigest()
            if verify.wait() or got!=expected: raise ValueError("GCS generation checksum mismatch")
        record.update(uri=uri,generation=gen,crc32c=crc,full_generation_readback_verified=True,
                      restore=["gcloud","storage","cp",uri+"#"+gen,name])
    return record


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",required=True,type=Path)
    p.add_argument("--source-dir",required=True,type=Path)
    p.add_argument("--mirror",action="store_true")
    p.add_argument("--supplement",action="store_true",help="Select the original source files and published partial-overlap figure.")
    a=p.parse_args()
    with ThreadPoolExecutor(max_workers=4) as pool:
        records=list(pool.map(lambda n:handle(n,a.source_dir,a.mirror),SUPPLEMENT if a.supplement else PATHS))
    with a.out.open("x") as out:
        json.dump(dict(status="PASS",release="1.3.0",commit=REV,files=records,bytes=sum(x["bytes"] for x in records)),out,indent=2)
        out.write("\n")


if __name__=="__main__":
    main()
