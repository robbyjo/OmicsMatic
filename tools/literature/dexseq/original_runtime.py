"""Restore checksum-pinned Bioconductor sources, qualify the installed DEXSeq and record exact dependencies."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import subprocess
import tarfile
import requests

SOURCES={
    "DEXSeq_1.58.0":("3.23","bioc","2bda7aa21b17fdc4c9baf9fbc905613738ceaebebfe81fe44e9a0816940501d3","95516e90d92d91220340283d3bc08278"),
    "DEXSeq_1.60.0":("3.24","bioc","767931c8715f2f5534360699b5dc2b94f27e60a5b662f52fef5a40afa752d658","9268f2227635bc8811b97143164de1b9"),
    "pasilla_1.40.0":("3.23","data/experiment","75122d45eb2c415d3e94d1b9bc9e4f6978c4504ef7e70f6bfeccb20547cb3db5","78c4e36274e193b4de3360470a37d9cb"),
    "airway_1.32.0":("3.23","data/experiment","829f654fc8075ac9d810574e8a8d4672e69e847c45fa2ce598d1ffbc30c7fe19","62e7f3d13529d4829c77f8f949beb018"),
    "cummeRbund_2.50.0":("3.21","bioc","887ad38f0fa6cf7910d49ac812b46b4742e2495bf28dfe16e891dc1f5d663fc4","e6233c5644ba01b3ccb02647bfe76b3c"),
    "IsoformSwitchAnalyzeR_2.12.0":("3.23","bioc","dd9623342a7d7cf1e254229995d3836be60e465e7579ed08a8fb02149a5d3904","f66ebe47879bcca563011c4dfbe0797c")}
PINS={"1.58.0":"847ca9b8fec10d109175501051311f6cca1453d7","1.60.0":"983708e4aef339c60bdf2e8652e6e831605bee56"}
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def fetch(root,name):
    release,kind,digest,md5=SOURCES[name]
    url=f"https://bioconductor.posit.co/packages/{release}/{kind}/src/contrib/{name}.tar.gz"
    path=root/"refs"/(name+".tar.gz");path.parent.mkdir(parents=True,exist_ok=True)
    if not path.exists():
        r=requests.get(url,timeout=120);r.raise_for_status()
        if hashlib.sha256(r.content).hexdigest()!=digest:raise ValueError("Unexpected source")
        path.write_bytes(r.content)
    if sha(path)!=digest:raise ValueError(path.name+" SHA mismatch")
    with path.open("rb") as f:
        if hashlib.file_digest(f,"md5").hexdigest()!=md5:raise ValueError("Bioconductor released MD5 mismatch")
    dest=root/"src"/name;dest.mkdir(parents=True,exist_ok=True)
    with tarfile.open(path) as t:t.extractall(dest,filter="data")
    desc=(dest/name.rsplit("_",1)[0]/"DESCRIPTION").read_text()
    fields={line.split(": ",1)[0]:line.split(": ",1)[1] for line in desc.splitlines() if ": " in line and not line[0].isspace()}
    return dict(name=name,source=url,bytes=path.stat().st_size,sha256=digest,bioconductor_md5=md5,license=fields["License"],
                upstream_revision=fields.get("git_last_commit"),bioconductor_release=release)
def probe(root,prefix,out):
    with ThreadPoolExecutor(max_workers=4) as ex:records=list(ex.map(lambda n:fetch(root,n),SOURCES))
    lib=prefix/"library";lib.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,R_LIBS_USER=str(lib))
    if not (lib/"DEXSeq").is_dir():subprocess.run(["R","CMD","INSTALL","--library="+str(lib),str(root/"refs/DEXSeq_1.58.0.tar.gz")],check=True,env=env)
    py=prefix/"python/bin/python";fields=["DEXSeq","DESeq2","BiocParallel","S4Vectors","GenomicRanges","IRanges","SummarizedExperiment","genefilter","Rsamtools","statmod","BiocManager"]
    code='suppressPackageStartupMessages(library(DEXSeq));p<-c('+','.join(json.dumps(s) for s in fields)+');cat(jsonlite::toJSON(list(R=R.version.string,Bioconductor=as.character(BiocManager::version()),packages=setNames(lapply(p,function(x)as.character(packageVersion(x))),p)),auto_unbox=TRUE))'
    r=json.loads(subprocess.check_output(["Rscript","--vanilla","-e",code],env=env));assert r["packages"]["DEXSeq"]=="1.58.0"
    pycode="import json,platform,importlib.metadata as m;print(json.dumps(dict(python=platform.python_version(),packages={n:m.version(n) for n in ('HTSeq','pysam','numpy')})))"
    p=json.loads(subprocess.check_output([str(py),"-c",pycode]))
    fingerprints={str(f.relative_to(lib/"DEXSeq")):sha(f) for f in [lib/"DEXSeq"/n for n in ("DESCRIPTION","NAMESPACE","R/DEXSeq.rdb","R/DEXSeq.rdx","python_scripts/dexseq_count.py","python_scripts/dexseq_prepare_annotation.py")]}
    out.write_text(json.dumps(dict(status="PASS",tested_library="$DEXSEQ_HOME/library",tested_python="$DEXSEQ_HOME/python/bin/python",
        tested_release="1.58.0",current_source_comparator="1.60.0",full_git_commits=PINS,sources=records,R=r,counting=p,
        samtools=subprocess.check_output(["samtools","--version-only"],text=True).strip(),installed_fingerprints=fingerprints),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True)
    p.add_argument("--prefix",type=Path,default=Path.home()/".local/opt/omicsmatic/dexseq/1.58.0");p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();probe(a.root.resolve(),a.prefix.absolute(),a.out)
