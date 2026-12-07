"""Restore the frozen public ashr sources and version the numerical benchmark input tables."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import subprocess
import requests

ASHR="cba7ded0d9ca0d7843dfe7ca3eecabde1202aa20"
PASILLA="748200e03ebbf3cd21ee282c3d774add6fa06e3b"
DESEQ="6a2a0ee60fa29c9152b997b6cbb3f3aeb0f32e7b"
CRAN="4a2b36250ed24dbbc56fc4e9364146a1f9ee80b9"
GCS="gs://fhs-data/joehanes/omicsmatic/references/ashr/2.2-63/"
raw="https://raw.githubusercontent.com/"
sources={
    "ashr_2.2-63.tar.gz":"https://cloud.r-project.org/src/contrib/ashr_2.2-63.tar.gz",
    "adaptive_shrinkage.Rmd":raw+"stephens999/ashr/"+ASHR+"/vignettes/adaptive_shrinkage.Rmd",
    "ashr-DESCRIPTION":raw+"stephens999/ashr/"+ASHR+"/DESCRIPTION",
    "DESCRIPTION":raw+"bioc/pasilla/"+PASILLA+"/DESCRIPTION",
    "pasilla_gene_counts.tsv":raw+"bioc/pasilla/"+PASILLA+"/inst/extdata/pasilla_gene_counts.tsv",
    "pasilla_sample_annotation.csv":raw+"bioc/pasilla/"+PASILLA+"/inst/extdata/pasilla_sample_annotation.csv",
    "DESeq2-lfcShrink.R":raw+"bioc/DESeq2/"+DESEQ+"/R/lfcShrink.R",
    "DESeq2-DESCRIPTION":raw+"bioc/DESeq2/"+DESEQ+"/DESCRIPTION",
    "CRAN-DESCRIPTION":raw+"cran/ashr/"+CRAN+"/DESCRIPTION"
}
known={
    "ashr_2.2-63.tar.gz":"7fa1957ed3cf0f1f20939b6ebf71fc04ab983ca77616f7b80ce9e9e6fad457c9",
    "pasilla_gene_counts.tsv":"ea0dafbfcc600559644cfe7dd5cc8de809d631eb64ba3089aaa25c2fa0954dad",
    "pasilla_sample_annotation.csv":"1844f871ca5d750f41685c73b87bd7dda291ec0d52304c1afb46a17ae88db745",
    "pasilla.tsv":"fbf5eb5cf6551a448e4d3f23698cbd8da8a8ad1bbea1f4ff8b8e8c7d69029890",
    "pasilla-finite.tsv":"60898ef7fe4afd17c9a7015612e45272e82276e6dddad947eb1fc3a4a0948760",
    "vignette-spiky.tsv":"957d8981f6e2e4c6232e77abf26b20d7acc4d862aca171649681ce4aff1bfc21",
    "vignette-bignormal.tsv":"a3d090aa2ea8e848ea5d900618cbc7dbde12edc0551097fc17c51063fecf7950"
}


def digest(f):
    with f.open("rb") as inp:
        return hashlib.file_digest(inp,"sha256").hexdigest()


def source(root,name):
    target=root/name
    url=sources[name]
    response=requests.get(url,timeout=90)
    if name=="ashr_2.2-63.tar.gz" and response.status_code==404:
        url="https://cloud.r-project.org/src/contrib/Archive/ashr/ashr_2.2-63.tar.gz"
        response=requests.get(url,timeout=90)
    response.raise_for_status()
    h=hashlib.sha256(response.content).hexdigest()
    if h!=known.get(name,h):
        raise ValueError("Immutable source SHA-256 differs: "+name)
    if target.exists() and digest(target)!=h:
        raise ValueError("Refusing to overwrite changed source: "+name)
    if not target.exists():
        target.write_bytes(response.content)
    return dict(path="refs/"+name,source=url,bytes=target.stat().st_size,sha256=h)


def mirror(root,record):
    name=record["path"];target=root/name;expected=record["sha256"];uri=GCS+name
    cp=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(target),uri],capture_output=True,text=True)
    if cp.returncode and not any(s in cp.stderr for s in ("412","conditionNotMet","precondition")):
        raise RuntimeError(cp.stderr)
    meta=json.loads(subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=json"]))
    gen=str(meta["generation"])
    crc=meta.get("crc32c_hash",meta.get("crc32c"))
    if int(meta["size"])!=target.stat().st_size or not crc:
        raise ValueError("Incorrect GCS file metadata: "+name)
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as verify:
        got=hashlib.file_digest(verify.stdout,"sha256").hexdigest()
        if verify.wait() or got!=expected:
            raise ValueError("GCS generation checksum mismatch: "+name)
    record.update(uri=uri,generation=gen,crc32c=crc,full_generation_readback_verified=True,
                  restore=["gcloud","storage","cp",uri+"#"+gen,name])
    return record


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--include-benchmarks",action="store_true")
    parser.add_argument("--mirror",action="store_true")
    a=parser.parse_args();root=a.root.resolve();refs=root/"refs";refs.mkdir(exist_ok=True,parents=True)
    with ThreadPoolExecutor(max_workers=4) as pool:
        records=list(pool.map(lambda x: source(refs,x),sources))
        if a.include_benchmarks:
            for name in ("pasilla.tsv","pasilla-finite.tsv","vignette-spiky.tsv","vignette-bignormal.tsv"):
                f=root/"inputs"/name
                if digest(f)!=known[name]:
                    raise ValueError("Pinned numerical benchmark data differs: "+name)
                records.append(dict(path="inputs/"+name,source="original_inputs.R",bytes=f.stat().st_size,sha256=known[name]))
        if a.mirror: records=list(pool.map(lambda x:mirror(root,x),records))
    a.out.write_text(json.dumps(dict(status="PASS",version="2.2-63",upstream_commit=ASHR,cran_mirror_commit=CRAN,
                                pasilla_commit=PASILLA,deseq2_source_commit=DESEQ,files=records,
                                bytes=sum(x["bytes"] for x in records)),indent=2)+"\n")
