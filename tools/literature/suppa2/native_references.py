"""Recover the six measured GEUVADIS Salmon matrices and their matching GENCODE 27 annotation."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import urllib.request

COMMIT="02887f7d73454ccbe54f44f1ddd22c445729ce52"
BASE=f"https://raw.githubusercontent.com/mikelove/tximportData/{COMMIT}/inst/extdata/"
GTF="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_27/gencode.v27.annotation.gtf.gz"
STORE="gs://fhs-data/joehanes/omicsmatic/references/suppa2/geuvadis-gencode27-v1/"
SAMPLES=("ERR188297","ERR188088","ERR188329","ERR188288","ERR188021","ERR188356")

def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()

def fetch(task):
    dest,name,url=task
    file=dest/name
    if not file.exists():
        with tempfile.NamedTemporaryFile(dir=dest,delete=False) as out:
            partial=Path(out.name)
            try:
                with urllib.request.urlopen(url,timeout=150) as response:shutil.copyfileobj(response,out)
            except Exception:
                partial.unlink(missing_ok=True)
                raise
        partial.replace(file)
    size=file.stat().st_size
    if size<=0:raise ValueError(name)
    checksum=sha(file)
    uri=STORE+name
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(file),uri],capture_output=True,text=True)
    if cp.returncode and not any(x in cp.stderr for x in ("412","conditionNotMet","precondition")):
        raise RuntimeError(cp.stderr)
    d=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    generation=str(d["generation"])
    crc=d.get("crc32c_hash",d.get("crc32c"))
    if not crc or int(d["size"])!=size:raise ValueError(name+" GCS size or CRC")
    with tempfile.NamedTemporaryFile(dir=dest) as readback:
        subprocess.run(["gcloud","storage","cat",uri+"#"+generation],stdout=readback,check=True)
        readback.flush()
        if sha(Path(readback.name))!=checksum:raise ValueError(name+" full generation readback differs")
    return dict(name=name,source=url,uri=uri,generation=generation,bytes=size,sha256=checksum,crc32c=crc,
                restore=["gcloud","storage","cp",uri+"#"+generation,name])

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    args=p.parse_args();dest=args.root/"inputs";dest.mkdir(parents=True,exist_ok=True)
    files=[("gencode.v27.annotation.gtf.gz",GTF),("samples.txt",BASE+"samples.txt")]
    for sample in SAMPLES:
        for data in ["quant.sf.gz","cmd_info.json"]:
            files.append((sample+"."+data,BASE+"salmon/"+sample+"/"+data))
    with ThreadPoolExecutor(max_workers=3) as pool:
        records=list(pool.map(fetch,[(dest,name,url) for name,url in files]))
    with (dest/"quant-samples.tsv").open("w") as out:
        out.write("sample\tquant\n")
        for sample in SAMPLES:
            cmd=json.loads((dest/(sample+".cmd_info.json")).read_text())
            assert cmd["salmon_version"]=="0.8.2" and "gencode.v27" in cmd["index"]
            out.write(sample+"\t"+sample+".quant.sf.gz\n")
    with gzip.open(dest/"gencode.v27.annotation.gtf.gz","rt") as gtf,(dest/"chr17.gtf").open("w") as out:
        exons=0
        for line in gtf:
            if line.startswith("chr17\t") and line.split("\t",3)[2]=="exon":
                out.write(line);exons+=1
    assert exons>10000
    args.out.write_text(json.dumps(dict(status="PASS",commit=COMMIT,salmon="0.8.2",annotation="GENCODE v27",
        measured_samples=list(SAMPLES),full_generation_readback=True,chromosome17_exons=exons,
        chr17_exon_gtf_sha256=sha(dest/"chr17.gtf"),references=records),indent=2)+"\n")
if __name__=="__main__":main()
