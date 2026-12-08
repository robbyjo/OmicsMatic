"""Build the recoverable human hg19 chr1 reference and reread its exact cloud generation."""
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tarfile
import time

PREFIX=Path.home()/".local/opt/omicsmatic/ciri/1.1.3"
SOURCE="https://github.com/bioinfo-biols/CIRIquant/releases/download/v0.2.0/test_data.tar.gz"
RUNTIME="https://github.com/bioinfo-biols/CIRIquant/releases/download/v1.1.3/CIRIquant-v1.1.3.tar.gz"
STANDALONE="https://conda.anaconda.org/bioconda/noarch/ciri2-2.0.6-pl5321hdfd78af_0.conda"
CODE="https://codeload.github.com/bioinfo-biols/CIRIquant/tar.gz/refs/tags/v1.1.3"
def sha(p):
    with p.open("rb") as handle:return hashlib.file_digest(handle,"sha256").hexdigest()
def save(p,record):p.write_text(json.dumps(record,indent=2,sort_keys=True)+"\n")
def cloud(f):
    key="gs://fhs-data/joehanes/omicsmatic/references/ciri/1.1.3/"+f.name
    cmd=["gcloud","storage","objects","describe",key]
    if subprocess.run(cmd+["--format=value(generation)"],capture_output=True).returncode:
        subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(f),key],check=True)
    meta=json.loads(subprocess.check_output(cmd+["--format=json"]))
    uri=key+"#"+str(meta["generation"]);local=sha(f)
    with subprocess.Popen(["gcloud","storage","cat",uri],stdout=subprocess.PIPE) as reader:
        assert hashlib.file_digest(reader.stdout,"sha256").hexdigest()==local and reader.wait()==0
    assert int(meta["size"])==f.stat().st_size
    return dict(file=f.name,uri=key,generation=str(meta["generation"]),bytes=f.stat().st_size,sha256=local,
                crc32c=meta["crc32c_hash"],fully_reread=True,restore=["gcloud","storage","cp",uri,f.name])
def main(d):
    ref=d/"test_data/quant"
    start=time.monotonic()
    while not (ref/"chr1.fa.sa").is_file() or "Real time:" not in (d/"bwa-index.log").read_text() or "Total time for call to driver" not in (d/"hisat-index.log").read_text():
        if time.monotonic()-start>3600:raise TimeoutError("Source reference indexes not completed")
        time.sleep(2)
    names=["chr1.fa","chr1.gtf"]+["chr1.fa."+s for s in ("amb","ann","bwt","pac","sa")]+[f"chr1.fa.{i}.ht2" for i in range(1,9)]
    files={n:sha(ref/n) for n in names}
    out=d/"hg19-chr1-original-indices.tar.gz"
    if not out.exists():
        with out.open("xb") as stream,gzip.GzipFile(fileobj=stream,mode="wb",compresslevel=2,mtime=0) as zipped,tarfile.open(fileobj=zipped,mode="w|") as tar:
            for n in names:
                src=ref/n;t=tarfile.TarInfo(n);t.size=src.stat().st_size;t.mode=0o644
                with src.open("rb") as handle:tar.addfile(t,handle)
    with tarfile.open(out) as tar:assert {e.name:hashlib.file_digest(tar.extractfile(e),"sha256").hexdigest() for e in tar}==files
    artifacts={}
    for n,u in [("CIRIquant-v1.1.3.tar.gz",RUNTIME),("test_data.tar.gz",SOURCE),("source-v1.1.3.tar.gz",CODE),("ciri2-2.0.6-pl5321hdfd78af_0.conda",STANDALONE)]:
        artifacts[n]=dict(url=u,sha256=sha(d/n),bytes=(d/n).stat().st_size)
    rec=cloud(out);rec["members"]=files;rec["reference_source"]=SOURCE
    save(d/"ORIGINAL-REFERENCES.json",dict(status="PASS",references=[rec],publisher_distributions=artifacts,
         note="The cloud bundle contains only the human hg19 chromosome-1 FASTA, GTF and associated BWA/HISAT2 indices. All accession-derived reads remain in private scientific storage."))
if __name__=="__main__":main(Path(sys.argv[1]).resolve())
