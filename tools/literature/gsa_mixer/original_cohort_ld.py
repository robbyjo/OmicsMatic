"""Build GSA-MiXeR 2.1.1 chromosome-specific binary LD references from its documented 1000G inputs."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import struct
import subprocess
from original_run import invoke, RUNTIME
from original_references import GCS, digest, GSA, LD


def verify(chrom, inputs, output):
    bim=inputs/("1000G.EUR.QC."+str(chrom)+".bim")
    raw=inputs/("1000G.EUR.QC."+str(chrom)+".run4.ld")
    name="prepared/1000G.EUR.QC."+str(chrom)+".bin"
    target=output/Path(name).name
    size=target.stat().st_size
    expected=digest(target)
    with target.open("rb") as f:
        nref,ntag,nmap=struct.unpack("<iiQ",f.read(16))
    nmarkers=sum(1 for _ in bim.open())
    if not (nref==ntag==nmap==nmarkers):
        raise ValueError("Native LD binary dimensions differ from the paired BIM")
    record=dict(path=name,bytes=size,sha256=expected,chromosome=chrom,bim_markers=nmarkers,
                paired_bim_sha256=digest(bim),source_ld_sha256=digest(raw))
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


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--inputs",type=Path,required=True)
    ap.add_argument("--output",type=Path,required=True)
    ap.add_argument("--receipt",type=Path,required=True)
    ap.add_argument("--runtime",type=Path,default=RUNTIME)
    ap.add_argument("--already-built",action="store_true")
    a=ap.parse_args()
    inputs=a.inputs.resolve(strict=True)
    work=a.output.absolute()
    if not a.already_built:
        work.mkdir(parents=True,exist_ok=False)
        rt=a.runtime.resolve(strict=True)
        invoke([rt/"bin/python",rt/"precimed/mixer.py","plsa","--lib",rt/"lib/libbgmg.so",
                "--bim-file",inputs/"1000G.EUR.QC.@.bim","--ld-file",inputs/"1000G.EUR.QC.@.run4.ld",
                "--use-complete-tag-indices","--chr2use","21-22","--exclude-ranges","[]","--threads","1","--seed","123",
                "--savelib-file",work/"1000G.EUR.QC.@.bin","--out",work/"prepare"],work,"prepare")
    with ThreadPoolExecutor(max_workers=2) as pool:
        records=list(pool.map(lambda chrom:verify(chrom,inputs,work),(21,22)))
    a.receipt.write_text(json.dumps(dict(status="PASS",mixer_commit=GSA,data_commit=LD,files=records),indent=2)+"\n")
