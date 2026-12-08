"""Extract a small authentic study-era human VEST4 panel from the original dbNSFP 4.7a public academic ZIP."""
import argparse
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import struct
import zipfile
import zlib

import requests

URL = "https://usf.box.com/shared/static/nqgw17r4zzuluk5ginqm33hhopiak26c"
SIZE = 36781186299


def grab(start, end):
    response=requests.get(URL,headers={"Range":f"bytes={start}-{end}"},timeout=120,stream=True)
    response.raise_for_status()
    assert response.status_code==206 and response.headers["Content-Range"]==f"bytes {start}-{end}/{SIZE}"
    return response


def extract(root,coords):
    # ZIP64 central-directory entry, verified against this stored member's local header.
    tail=grab(SIZE-131072,SIZE-1).content
    needle=b"dbNSFP4.7a_variant.chr11.gz"
    i=tail.index(needle)-46
    header=struct.unpack_from("<4s6H3I5H2I",tail,i)
    assert header[0]==b"PK\x01\x02" and header[4]==0 and header[-1]==0xffffffff
    extra=tail[i+46+header[10]:i+46+header[10]+header[11]]
    assert extra[:4]==b"\x01\x00\x08\x00"
    offset=struct.unpack_from("<Q",extra,4)[0]
    local=grab(offset,offset+255).content
    n,e=struct.unpack_from("<HH",local,26)
    assert local[:4]==b"PK\x03\x04" and local[30:30+n]==needle
    start=offset+30+n+e
    target={tuple(row) for row in csv.reader(coords.open(),delimiter="\t")}
    target.discard(("chrom","pos","ref","alt"))
    assert len(target)==11
    latest=max(int(q[1]) for q in target)
    digest=hashlib.sha256(); consumed=0
    complete=False; selected=[]; identified=set();seen=0; varied=missing=multi=0
    with grab(start,start+header[8]-1) as response:
        class Tracking(io.RawIOBase):
            def readable(self):return True
            def readinto(self,b):
                nonlocal consumed
                value=response.raw.read(len(b));b[:len(value)]=value
                consumed+=len(value);digest.update(value)
                return len(value)
        with gzip.GzipFile(fileobj=io.BufferedReader(Tracking(),buffer_size=524288)) as gz:
            first=gz.readline()
            h=first.decode().rstrip("\r\n").split("\t")
            ix=h.index("VEST4_score"); it=h.index("Ensembl_transcriptid"); ip=h.index("pos(1-based)")
            for raw in gz:
                row=raw.decode().rstrip("\r\n").split("\t"); key=tuple(row[:4])
                if int(row[ip])>latest:
                    complete=True;break
                seen+=1
                vals=row[ix].split(";"); transcripts=row[it].split(";")
                multi_slot=len(transcripts)>1
                distinct=len({s for s in vals if s not in {".",""}})>1
                partial=any(s=="." for s in vals) and any(s!="." for s in vals)
                wanted=seen<=160 or key in target or (multi_slot and multi<128) or (distinct and varied<128) or (partial and missing<64)
                if wanted:
                    selected.append(raw)
                    multi+=multi_slot;varied+=distinct;missing+=partial
                    if key in target:identified.add(key)
    assert complete and multi>=128 and varied>=128 and missing>=64
    filename=root/"dbNSFP4.7a-chr11-measured.tsv.gz"
    with gzip.GzipFile(filename=str(filename),mode="wb",mtime=0) as f:
        f.write(first);f.writelines(selected)
    result=dict(status="PASS",url=URL,release="dbNSFP 4.7a",archive_bytes=SIZE,member=needle.decode(),compressed_member_bytes=header[8],
                data_offset=start,consumed_compressed_prefix=consumed,source_prefix_sha256=digest.hexdigest(),inspected=seen,
                selected=len(selected),multi_transcript_rows=multi,distinct_finite_score_rows=varied,partially_missing_vectors=missing,
                matched_study_keys=len(identified),expected_study_keys=len(target),source_subset_sha256=hashlib.sha256(filename.read_bytes()).hexdigest())
    (root/"REFERENCE-SLICE.json").write_text(json.dumps(result,indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path);p.add_argument("coords",type=Path)
    a=p.parse_args();extract(a.root,a.coords)
