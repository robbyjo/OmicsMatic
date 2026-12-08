"""Recover a compact, allele-frequency reference for GRCh38 biallelic interval SVs."""
import argparse
import base64
import collections
import gzip
import hashlib
import io
import json
import math
from pathlib import Path
import subprocess

import requests

URL = "https://storage.googleapis.com/gcp-public-data--gnomad/release/4.1/genome_sv/gnomad.v4.1.sv.sites.vcf.gz"
GENERATION = "1713312040472933"
MD5 = "PuYUlRwvDDZlmEKHb3zgug=="
BYTES = 1743544245
TYPES = {"DEL", "DUP", "INV"}
DEST = "gs://fhs-data/joehanes/omicsmatic/references/delly/gnomad-sv-4.1/"


def run(directory):
    directory.mkdir(parents=True, exist_ok=True)
    source = directory / "gnomad.v4.1.sv.sites.vcf.gz"
    digests = hashlib.md5(), hashlib.sha256()
    with requests.get(URL, params={"generation": GENERATION}, stream=True, timeout=(20,180)) as response:
        response.raise_for_status()
        assert response.headers["x-goog-generation"] == GENERATION
        with source.open("wb") as f:
            for buf in response.iter_content(4*1024**2):
                f.write(buf)
                for digest in digests:
                    digest.update(buf)
    assert source.stat().st_size == BYTES and base64.b64encode(digests[0].digest()).decode() == MD5
    keep = directory / "GRCh38-gnomadSV-v4.1-biallelic-PASS-interval-AF.tsv.gz"
    counts = collections.Counter()
    with gzip.open(source,"rt") as stream, keep.open("wb") as raw, gzip.GzipFile(filename="",fileobj=raw,mode="wb",mtime=0) as writer:
        writer.write(b"chrom\tpos\tend\tsvtype\tgnomad_id\taf\tan\n")
        for line in stream:
            if line[0]=="#":
                continue
            counts["source_records"] += 1
            chrom,pos,identifier,ref,alt,qual,filt,meta,*_ = line.rstrip("\n").split("\t")
            if filt!="PASS" or "," in alt:
                continue
            info = dict(v.split("=",1) for v in meta.split(";") if "=" in v)
            typ=info.get("SVTYPE")
            if typ not in TYPES or alt not in ("<DEL>","<DUP>","<INV>") or info.get("AF",".") in (".","") or "," in info["AF"]:
                continue
            af=float(info["AF"]);an=int(info["AN"]);end=int(info["END"])
            if not (0<=af<=1 and an>0 and end>int(pos)):
                continue
            counts[typ]+=1
            writer.write(("\t".join([chrom,pos,str(end),typ,identifier,info["AF"],str(an)])+"\n").encode())
    uri=DEST+keep.name
    sha=hashlib.file_digest(keep.open("rb"),"sha256").hexdigest()
    put=subprocess.run(["gcloud","storage","cp","--if-generation-match=0",str(keep),uri],capture_output=True,text=True)
    if put.returncode and not any(s in put.stderr.lower() for s in ("412","precondition","conditionnotmet")):
        raise RuntimeError(put.stderr)
    gen=subprocess.check_output(["gcloud","storage","objects","describe",uri,"--format=value(generation)"],text=True).strip()
    assert gen.isdigit()
    with subprocess.Popen(["gcloud","storage","cat",uri+"#"+gen],stdout=subprocess.PIPE) as proc:
        assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==sha and proc.wait()==0
    info=dict(status="PASS",source_url=URL,source_generation=GENERATION,source_bytes=BYTES,
              source_md5_base64=MD5,source_sha256=digests[1].hexdigest(),counts=dict(counts),
              filter="PASS, one symbolic DEL/DUP/INV ALT, finite AF, positive AN and increasing 1-based POS/END",
              reference=dict(uri=uri,generation=gen,bytes=keep.stat().st_size,sha256=sha,full_readback=True,
              restore=["gcloud","storage","cp",uri+"#"+gen,keep.name]))
    (directory/"FILTER-REFERENCE.json").write_text(json.dumps(info,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("directory",type=Path)
    run(p.parse_args().directory)
