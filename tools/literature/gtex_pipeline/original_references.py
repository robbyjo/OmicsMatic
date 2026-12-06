"""Recover the Broad sources, whole ENCODE quantifications, GTEx v8 matrices and the released kidney BED."""
import argparse
import base64
import concurrent.futures
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tarfile
import tempfile
from urllib.request import Request, urlopen

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from pinned_reference import mirror_original

PREFIX = "gs://fhs-data/joehanes/omicsmatic/references/gtex-pipeline/broad-728ea22/"
BROAD = "728ea22d24361cf659e10dd0ff71e2faecbeab03"
PYQTL = "4f731a0514df6704ba44834e33b80a38edbb2d48"
ADULT = "https://storage.googleapis.com/adult-gtex/"
GEX = "bulk-gex/v8/rna-seq/GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_"
GENS = [
    (GEX+"reads.gct.gz","1679335525959039",917091994,"HW7Jcxikd9f9grpyFDkl7g=="),
    (GEX+"tpm.gct.gz","1679335556724506",1625807147,"/2qt4O9bVeOK+f75i612Cw=="),
    ("references/v8/reference-tables/gencode.v26.GRCh38.genes.gtf","1702050789685201",134502408,"Op7OyQ3EXkRsByvGTszNtw=="),
    ("annotations/v8/metadata-files/GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt","1702051510323122",11512258,"OoY7ANsAoKCKXHkA1E6hGQ=="),
]
ENCODE = [
    ("ENCFF104VTJ","8aa745ab-5b24-493e-ad64-4cc36aa4e91d",9893569,"fc6046921c1de685116ca1ed7f97f001","rep1.rsem.genes.results"),
    ("ENCFF138PTY","6497adab-0af3-48c4-bafe-476575bcf8a3",26640348,"0abcb4613a3b36ebc875e9075a0d52f2","rep1.rsem.isoforms.results"),
    ("ENCFF201HGA","754d25fa-c7bd-40d3-88a3-75835f478e7c",9890501,"7e4338c5a1bdbb760d9c469c7ef5c4e8","rep2.rsem.genes.results"),
    ("ENCFF717EVE","43726664-8c44-4965-a0d5-85d9afa3bbfb",26661414,"fd62a4d97deedb9df2933a07a0defe00","rep2.rsem.isoforms.results"),
]
HIST = ADULT+"bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_expression_matrices.tar?generation=1675875512765905"
TAR_BYTES = 1134960640


def download(url, path, headers=None, expected_range=None):
    with urlopen(Request(url, headers=headers or {}), timeout=180) as src:
        if expected_range and (src.status != 206 or src.headers["Content-Range"] != expected_range):
            raise ValueError("Invalid original byte-range response")
        with path.open("xb") as out:
            shutil.copyfileobj(src, out, 1<<20)


def checksum(path):
    sha, md = hashlib.sha256(), hashlib.md5()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(2<<20), b""):
            sha.update(b)
            md.update(b)
    return sha.hexdigest(), md.hexdigest()


def rows(temp):
    for path,gen,n,md in GENS:
        yield dict(name=Path(path).name, source=ADULT+path+"?generation="+gen, source_generation=gen, bytes=n, md5=base64.b64decode(md).hex())
    for acc,uuid,n,md,name in ENCODE:
        yield dict(name=name, source=f"https://encode-public.s3.amazonaws.com/2016/02/04/{uuid}/{acc}.tsv", bytes=n, md5=md,
                   source_accession=acc, experiment="ENCSR000AEL", annotation="GENCODE v24", upstream_step="lrna-pe-rsem-quantification-step-v-1-2")
    yield dict(name="broad-gtex.tar.gz", source="https://codeload.github.com/broadinstitute/gtex-pipeline/tar.gz/"+BROAD,
               bytes=2199487, sha256="46af8d5214b63f4bcdfb283973e9c59fc2bc282b4821102529a83db8a712a31c")
    yield dict(name="pyqtl.tar.gz", source="https://codeload.github.com/broadinstitute/pyqtl/tar.gz/"+PYQTL, bytes=56004, sha256="4a9bbdbd3b65a69d38c94b7e8e7d8ceeb3f568c0ad3f217a9dc86b881453f0ef")
    off=0
    while off+512 <= TAR_BYTES:
        hdr = {"Range":f"bytes={off}-{off+511}", "Accept-Encoding":"identity"}
        with urlopen(Request(HIST,headers=hdr),timeout=60) as f:
            if f.status!=206 or f.headers["Content-Range"]!=f"bytes {off}-{off+511}/{TAR_BYTES}":
                raise ValueError("Archive directory range changed")
            h=f.read()
        if len(h)!=512 or not any(h):break
        entry=tarfile.TarInfo.frombuf(h,"utf-8","strict")
        if entry.name.endswith("Kidney_Cortex.v8.normalized_expression.bed.gz"):
            if not entry.isfile():raise ValueError("Unexpected tissue member type")
            begin=off+512;end=begin+entry.size-1
            yield dict(name=Path(entry.name).name,source=HIST,source_generation="1675875512765905",bytes=entry.size,
                       source_tar_member=entry.name,byte_start=begin,byte_end_inclusive=end,source_bytes=TAR_BYTES)
            break
        off+=512+(entry.size+511)//512*512
    else:raise ValueError("Public tissue member not located")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refs",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    parser.add_argument("--mirror",action="store_true")
    args=parser.parse_args()
    args.refs.mkdir(parents=True,exist_ok=True)
    def obtain(r):
        p=args.refs/r["name"]
        if not p.exists():
            with tempfile.TemporaryDirectory(dir=args.refs) as d:
                part=Path(d)/"original"
                if "byte_start" in r:
                    ran=f"bytes={r['byte_start']}-{r['byte_end_inclusive']}"
                    download(r["source"],part,{"Range":ran,"Accept-Encoding":"identity"},ran.replace("="," ")+f"/{r['source_bytes']}")
                else:download(r["source"],part)
                sh,md=checksum(part)
                if ("bytes" in r and r["bytes"]!=part.stat().st_size) or ("md5" in r and r["md5"]!=md) or ("sha256" in r and r["sha256"]!=sh):raise ValueError("Original differs: "+p.name)
                part.rename(p)
        sh,md=checksum(p)
        if any(r[k]!=v for k,v in {"bytes":p.stat().st_size,"sha256":sh,"md5":md}.items() if k in r):raise ValueError("Local original differs: "+p.name)
        r=dict(r,bytes=p.stat().st_size,sha256=sh,md5=md)
        return mirror_original(p,p.name,r,PREFIX) if args.mirror else r
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        out=list(ex.map(obtain,rows(args.refs)))
    if len(out)!=11:raise ValueError("Expected 11 public originals including the historical Kidney Cortex BED")
    with args.out.open("x") as f:
        json.dump(dict(status="PASS",objects=out,scope="Only original public source bytes; kidney BED is an original gzip member of the pinned public TAR."),f,indent=2)
        f.write("\n")


if __name__=="__main__":main()
