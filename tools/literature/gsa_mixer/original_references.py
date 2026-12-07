"""Restore release-matched GSA-MiXeR public sources, test data and chromosome 21/22 references."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import re
import subprocess
import requests

GSA = "ab28c098d5394b1c95c0f3494915da4e825e0d3e"
LD = "9d2c4f46eafdbf2740ca67ccd81109f548983f52"
GCS = "gs://fhs-data/joehanes/omicsmatic/references/gsa-mixer/2.1.1/"
LD_BASE = "reference/ldsc/1000G_EUR_Phase3_plink/"
FIXTURE = "precimed/mixer-test/data/"
OUT_PREFIX = "out_example/PGC_SCZ_0518_EUR_"
FILES = ["ldsc/" + f.format(c=c) for c in (21, 22) for f in
         ("1000G.EUR.QC.{c}.bim", "1000G.EUR.QC.{c}.run4.ld", "baseline_v2.2_1000G.EUR.QC.{c}.annot.gz")]
FILES += ["reference/gsa-mixer-" + f for f in ("gene-annot_10mar2023.csv", "baseline-annot_10mar2023.csv",
                                                 "geneset-annot_10mar2023_prunedoverlap0p8.txt")]
FILES += [OUT_PREFIX + f for f in ("SupplementaryTables.xlsx", "full.go_test_enrich.csv", "magma.gsa.out", "magma.step2.genes.out")]
FILES += ["toy/g1000_eur_hm3_chr" + c + "." + ext for c in ("21", "22", "21to22") for ext in ("bim", "bed", "fam")]
FILES += ["toy/g1000_eur_hm3_chr" + str(c) + ".annot.gz" for c in (21, 22)]
FILES += ["toy/" + f for f in ("trait1.sumstats.gz", "trait2.sumstats.gz", "go-file-gene.csv", "go-file-gene-overlap.csv",
                               "go-file-baseline.csv", "go-file-geneset.csv", "partial.log")]
FILES += ["README.md", "LICENSE", "Dockerfile", "scripts/process_gsa_mixer_output.py", "precimed/mixer-test/test_cli.py",
          "precimed/mixer-test/test_ld.py", "precimed/mixer.py", "precimed/mixer/cli.py", "precimed/mixer/utils.py",
          "precimed/mixer/libbgmg.py"]

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def handle(name, folder, mirror):
    target=folder/name
    target.parent.mkdir(exist_ok=True,parents=True)
    if name.startswith("ldsc/"):
        upstream="comorment/mixer/"+LD+"/"+LD_BASE+target.name
    else:
        upstream="precimed/gsa-mixer/"+GSA+"/"+(FIXTURE+target.name if name.startswith("toy/") else name)
    origin="https://raw.githubusercontent.com/"+upstream
    r=requests.get(origin,timeout=90)
    r.raise_for_status()
    is_pointer=r.content.startswith(b"version https://git-lfs.github.com/spec/v1\n")
    if is_pointer:
        expected=re.search(r"oid sha256:([0-9a-f]{64})",r.text).group(1)
        size=int(re.search(r"size (\d+)",r.text).group(1))
        url="https://media.githubusercontent.com/media/"+upstream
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
    if name == "toy/go-file-geneset.csv":
        record["restore_from_upstream_only"] = True
    elif mirror:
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
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--source-dir",required=True,type=Path)
    parser.add_argument("--mirror",action="store_true")
    args=parser.parse_args()
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows=list(pool.map(lambda name: handle(name,args.source_dir,args.mirror),FILES))
    with args.out.open("x") as out:
        json.dump(dict(status="PASS",release="2.1.1",gsa_mixer_commit=GSA,comorment_mixer_commit=LD,
                       files=rows,bytes=sum(r["bytes"] for r in rows)),out,indent=2)
        out.write("\n")


if __name__ == "__main__":
    main()
