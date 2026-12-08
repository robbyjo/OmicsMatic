"""Compare 26 selected P103 conflicting scores to complete chr11/19 from the actual dbNSFP 4.7a release."""
from annotation_reference import grab, SIZE, URL
import collections
import concurrent.futures
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path
import struct
import sys
import zlib


def scan(args):
    chrom,root,queries=args
    targets={tuple(q[k] for k in ("chrom","pos","ref","alt")):q["scores"] for q in queries if q["chrom"]==chrom}
    member="dbNSFP4.7a_variant.chr"+chrom+".gz"
    tail=grab(SIZE-131072,SIZE-1).content
    i=tail.index(member.encode())-46
    head=struct.unpack_from("<4s6H3I5H2I",tail,i)
    assert head[0]==b"PK\x01\x02" and head[4]==0 and head[-1]==0xffffffff
    ext=tail[i+46+head[10]:i+46+head[10]+head[11]]
    assert ext[:4]==b"\x01\x00\x08\x00"
    offset=struct.unpack_from("<Q",ext,4)[0]
    local=grab(offset,offset+255).content
    n,e=struct.unpack_from("<HH",local,26)
    assert local[:4]==b"PK\x03\x04" and local[30:30+n]==member.encode()
    start=offset+30+n+e
    digest=hashlib.sha256()
    state=[0,0];wanted=[];source={}
    with grab(start,start+head[8]-1) as response:
        class Tracking(io.RawIOBase):
            def readable(self):return True
            def readinto(self,b):
                v=response.raw.read(len(b)); b[:len(v)]=v;digest.update(v)
                state[0]+=len(v);state[1]=zlib.crc32(v,state[1]);return len(v)
        with gzip.GzipFile(fileobj=io.BufferedReader(Tracking(),buffer_size=1024*1024)) as stream:
            first=stream.readline()
            h=first.decode().rstrip("\r\n").split("\t")
            idx=[h.index(k) for k in ("hg19_chr","hg19_pos(1-based)","ref","alt")]
            score=h.index("VEST4_score");tx=h.index("Ensembl_transcriptid")
            inspected=0
            # Check secondary coordinates for every line; GRCh37 rearrangements need not follow primary sort order.
            for line in stream:
                inspected+=1
                left=line.split(b"\t",max(idx)+1)
                key=tuple(left[k].decode() for k in idx)
                if key not in targets:continue
                fields=line.decode().rstrip("\r\n").split("\t")
                slots=fields[score].split(";")
                if slots!=["."]: assert len(slots)==len(fields[tx].split(";"))
                source.setdefault(key,[]).extend(float(s) for s in slots if s!=".")
                wanted.append(line)
    assert state[0]==head[8] and state[1]==head[7],(state,head[7:9])
    with gzip.GzipFile(filename=str(root/("conflicts-chr"+chrom+".tsv.gz")),mode="wb",mtime=0) as f:
        f.write(first);f.writelines(wanted)
    counts=collections.Counter(alleles=len(targets),source_rows=len(wanted))
    for k,scores in targets.items():
        reported=list(map(float,scores.split(";"))); got=source.get(k,[])
        counts["published_distinct_values"]+=len(reported);counts["reported_with_any_source_match"]+=sum(any(abs(r-v)<1e-8 for v in got) for r in reported)
        counts["reported_matching_max"]+=sum(bool(got) and abs(r-max(got))<1e-8 for r in reported)
        counts["keys_all_reported_in_source"]+=bool(got) and all(any(abs(r-v)<1e-8 for v in got) for r in reported)
        counts["keys_with_absent_reported_values"]+=not got or any(all(abs(r-v)>=1e-8 for v in got) for r in reported)
    return dict(member=member,compressed_bytes=head[8],full_compressed_member_sha256=digest.hexdigest(),crc32=head[7],all_member_bytes_read_and_crc_checked=True,
                source_records_examined=inspected,counts=counts,subset_sha256=hashlib.sha256((root/("conflicts-chr"+chrom+".tsv.gz")).read_bytes()).hexdigest())


if __name__=="__main__":
    root=Path(sys.argv[1]);rows=list(csv.DictReader(Path(sys.argv[2]).open(),delimiter="\t"))
    with concurrent.futures.ThreadPoolExecutor(2) as pool:
        results=dict(zip(["11","19"],pool.map(scan,[(c,root,rows) for c in ["11","19"]])))
    assert sum(r["counts"]["alleles"] for r in results.values())==26
    (root/"P103-CONFLICTS-DIRECT.json").write_text(json.dumps(dict(status="PASS",URL=URL,study="P103",selection="11 chr11 and 15 chr19 ambiguous alleles from the published GRCh37 data",chromosomes=results),indent=2)+"\n")
