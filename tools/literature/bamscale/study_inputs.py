"""Restore the public P011 control reads, authors' hg19 annotations and historical binaries."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from zipfile import ZipFile
import requests

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from macs3_hmmratac.jurkat_inputs import fetch

ACC = "SRR39990697"
COMMIT = "11d67b12d0700c3a367454540d3570cc4bf15bcd"
AUTHOR = "https://raw.githubusercontent.com/Gang-Zhen/ENDseq/"+COMMIT+"/ENDseq_pipeline_pub/"
BLOBS = {
    "Snakefile":"d71246a76756624874dc952a34f9b8a54a5f337f",
    "config.yaml":"afac97d6608b18d5be2f239543b4c80481bf8b31",
    "anno_files/hg19.BLACKLISTED.MERGED.bed":"741f01139de0609131ccfe2c72070fa399a6a34c",
    "anno_files/hg19.chrom.sizes.txt":"3b8edc62d6a17829b2c8a00990b9c02548b57ec9",
}
DIST = {
    "trimmomatic.zip": ("https://github.com/usadellab/Trimmomatic/releases/download/v0.39/Trimmomatic-0.39.zip",
                         133577,"2f7a5de11416899e5b38d3131019bc655946f770f9b7df5355d6a36acbcc488c"),
    "bowtie2.zip": ("https://downloads.sourceforge.net/project/bowtie-bio/bowtie2/2.2.5/bowtie2-2.2.5-linux-x86_64.zip",
                    26413746,"13844d1aab4801eafea5d9c5fb722bd4cabc69432ef1c504f6e71d1424f91142"),
}


def write_once(file, data):
    if file.exists():
        if file.read_bytes() != data:
            raise ValueError("Existing input differs: "+str(file))
    else:
        with file.open("xb") as out:
            out.write(data)


def get(url):
    r=requests.get(url,timeout=(15,90))
    r.raise_for_status()
    return r.content


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    a=p.parse_args()
    d=a.root.resolve()
    d.mkdir(exist_ok=True)
    sources=[]
    for rel,oid in BLOBS.items():
        url=AUTHOR+rel
        b=get(url)
        if hashlib.sha1(b"blob "+str(len(b)).encode()+b"\0"+b).hexdigest()!=oid:
            raise ValueError("Author Git blob changed: "+rel)
        name=Path(rel).name
        write_once(d/name,b)
        sources.append(dict(file=name,source=url,git_blob=oid,bytes=len(b),sha256=hashlib.sha256(b).hexdigest()))
    for name,(url,size,sha) in DIST.items():
        f=d/name
        b=f.read_bytes() if f.exists() else get(url)
        if len(b)!=size or hashlib.sha256(b).hexdigest()!=sha:
            raise ValueError("Distribution differs: "+name)
        write_once(f,b)
        sources.append(dict(file=name,source=url,bytes=size,sha256=sha))
    for file,selected in [("trimmomatic.zip",("trimmomatic-0.39.jar","TruSeq3-SE.fa")),
                          ("bowtie2.zip",("bowtie2-align-s","bowtie2-inspect-s","bowtie2"))]:
        with ZipFile(d/file) as archive:
            if archive.testzip() is not None:
                raise ValueError("ZIP member CRC failed")
            for n in selected:
                names=[k for k in archive.namelist() if Path(k).name==n]
                if len(names)!=1: raise ValueError("Ambiguous ZIP member "+n)
                write_once(d/n,archive.read(names[0]))
                if n.startswith("bowtie2"): (d/n).chmod(0o700)
    version=subprocess.check_output([d/"bowtie2-align-s","--version"],text=True).splitlines()[0]
    if "2.2.5" not in version: raise ValueError(version)
    source="https://locate.ncbi.nlm.nih.gov/sdl/2/retrieve?acc="+ACC
    meta=json.loads(get(source))
    size=1512409316
    md5="c69bf6d4049cb4565e08ba4512f8b26d"
    if not any(f.get("name")==ACC and f.get("type")=="sra" and f.get("md5")==md5 and f.get("size")==size
               for r in meta["result"] for f in r["files"]):
        raise ValueError("NCBI run checksum changed")
    sources.append(fetch(d,ACC+".sra","https://sra-pub-run-odp.s3.amazonaws.com/sra/"+ACC+"/"+ACC,size,"md5",md5))
    result=dict(status="PASS",accession=ACC,author_commit=COMMIT,files=sources,bowtie2_version=version,
                reported_bowtie2="2.2.5.1",reconstructed_bowtie2="2.2.5",trimmomatic="0.39")
    write_once(d/"sources.json",(json.dumps(result,indent=2)+"\n").encode())


if __name__=="__main__":
    main()
