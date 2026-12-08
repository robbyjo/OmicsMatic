"""Compare scientifically relevant BAM fields in input order; export only aggregate counts and digests.

Reads raw BAM/BGZF so permitted aligned-source operations can be compared even when their
historical CIGAR strings no longer span the trimmed sequence. All coordinates are zero-based here.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
from itertools import zip_longest
import json
from pathlib import Path
import re
import struct
from bam_run import PROFILES, sha, source_input

CORE=struct.Struct("<iiBBHHHiiii")
TYPES={"c":"b","C":"B","s":"h","S":"H","i":"i","I":"I","f":"f","d":"d"}
METRICS=("Total","Merged (trimming)","Merged (overlap)","Kept PE/SR","Trimmed SR","Adapter dimers/chimeras","Failed Key")
FIELDS=("reference","position","mapq","flags","mate_reference","mate_position","template_length","name","cigar","length","packed_sequence","quality","tags")

def i32(f):
    return struct.unpack("<i",f.read(4))[0]

def bam(path):
    with gzip.open(path,"rb") as f:
        if f.read(4)!=b"BAM\1":raise ValueError("Invalid BAM magic")
        f.read(i32(f))
        references=[]
        for _ in range(i32(f)):
            references.append((f.read(i32(f)),i32(f)))
        yield references
        while size:=f.read(4):
            n=struct.unpack("<i",size)[0]
            buf=f.read(n)
            if len(buf)!=n:raise ValueError("Truncated BAM record")
            rid,pos,nname,mapq,_,ncigar,flags,length,mrid,mpos,tlen=CORE.unpack_from(buf)
            off=CORE.size
            name=buf[off:off+nname];off+=nname
            cigar=buf[off:off+4*ncigar];off+=4*ncigar
            seq=buf[off:off+(length+1)//2];off+=(length+1)//2
            if length%2 and seq:seq=seq[:-1]+bytes([seq[-1]&240])
            qual=buf[off:off+length];off+=length
            tags={}
            while off<len(buf):
                key=buf[off:off+2].decode("ascii");kind=chr(buf[off+2]);off+=3
                if kind in TYPES:
                    fmt="<"+TYPES[kind]
                    value=struct.unpack_from(fmt,buf,off)[0]
                    off+=struct.calcsize(fmt)
                    if key!="FF":kind="int" if kind in "cCsSiI" else "float"
                elif kind=="A":
                    value=buf[off:off+1];off+=1
                elif kind in ("Z","H"):
                    end=buf.index(0,off)
                    value=buf[off:end];off=end+1
                elif kind=="B":
                    sub=chr(buf[off]);size=struct.unpack_from("<i",buf,off+1)[0]
                    width=struct.calcsize("<"+TYPES[sub])
                    end=off+5+size*width
                    value=(sub,buf[off+5:end]);off=end
                else:raise ValueError("Unsupported BAM auxiliary type")
                if key in tags:raise ValueError("Duplicate BAM tag")
                tags[key]=(kind,value)
            yield rid,pos,mapq,flags,mrid,mpos,tlen,name,cigar,length,seq,qual,tuple(sorted(tags.items()))

def describe(row,counts):
    flags=row[3];tags=dict(row[-1])
    counts["records"]+=1
    counts["bases"]+=row[9]
    if flags&1024:counts["duplicate_marked_records"]+=1
    if flags&512:counts["failed_qc_records"]+=1
    if not flags&4:counts["aligned_records"]+=1
    if "FF" in tags:counts["FF_"+str(tags["FF"][1])]+=1
    if "ZQ" in tags:
        codes=tags["ZQ"][1]
        if all(i in b"KDL" for i in codes):counts["ZQ_"+codes.decode("ascii")]+=1
        else:counts["ZQ_other"]+=1
    if flags&4 and (row[8] or row[0]!=-1):counts["unaligned_records_retaining_coordinates_or_cigar"]+=1

def compare(expected,actual):
    errs=Counter();metrics=Counter()
    a=hashlib.sha256();b=hashlib.sha256()
    if next(expected)!=next(actual):errs["reference_dictionary"]+=1
    different=0;eq=0
    for row,col in zip_longest(expected,actual):
        if row is not None:
            a.update(repr(row).encode("ascii")+b"\n")
            describe(row,metrics)
        if col is not None:b.update(repr(col).encode("ascii")+b"\n")
        if row==col:eq+=1;continue
        different+=1
        if row is None:errs["unexpected_record"]+=1;continue
        if col is None:errs["missing_record"]+=1;continue
        for field,x,y in zip(FIELDS,row,col):
            if x!=y:errs[field]+=1
        if row[-1]!=col[-1]:
            x,y=dict(row[-1]),dict(col[-1])
            for key in x.keys()|y.keys():
                if x.get(key)!=y.get(key):errs["tag_"+key]+=1
        if row[9]==col[9] and row[10]!=col[10]:
            errs["different_bases"]+=sum((x&15)!=(y&15) for x,y in zip(row[10],col[10]))+sum((x>>4)!=(y>>4) for x,y in zip(row[10],col[10]))
        if row[9]==col[9] and row[11]!=col[11]:
            errs["different_quality_scores"]+=sum(x!=y for x,y in zip(row[11],col[11]))
    return {"matching":not bool(errs),"matched_records":eq,"differing_records":different,
            "source":dict(metrics),"differing_fields":dict(sorted(errs.items())),
            "original_canonical_sha256":a.hexdigest(),"native_canonical_sha256":b.hexdigest()}


def selection(original,inp,tally):
    source=bam(inp);next(source)
    lens={}
    for r in source:
        name=r[7];length=r[9]
        lens.setdefault(name,[]).append(length)
    records=bam(original)
    yield next(records)
    for r in records:
        if r[3]&(1|1024):continue
        l1,l2=lens[r[7]];length=r[9]
        overlap=min(l1,length)+min(l2,length)-length
        tally["merged_clusters"]+=1
        if overlap<11:tally["below_overlap"]+=1
        if length<30:tally["below_length"]+=1
        if overlap<11 and length<30:tally["below_both"]+=1
        if overlap>=11 and length>=30:
            tally["eligible_merged"]+=1
            yield r

def direct_counts(path):
    lines=path.read_text().splitlines()
    return {key:int(re.search(r"(\d+)\s*$",line.split("\t")[0]).group()) for key,line in zip(METRICS,lines)}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("stage",type=Path);p.add_argument("original_root",type=Path)
    p.add_argument("--native",default="native");p.add_argument("--output",type=Path,required=True)
    args=p.parse_args();results={}
    for name,profile in PROFILES.items():
        tree,driver,panel,ancient,keep,aligned,keys=profile
        direct=args.stage/"direct"/name; native=args.stage/args.native/name
        source=direct/"reads.bam";inputfile=source_input(args.original_root,args.stage,panel)
        if not native.is_dir():raise RuntimeError(f"Missing {name} packaged output")
        orig_counts=direct_counts(direct/"summary.txt")
        with (native/"report.tsv").open() as f:
            tally={r[0]:int(r[1]) for r in list(csv.reader(f,delimiter="\t"))[1:]}
        entire=compare(bam(source),bam(native/"reads.bam"))
        inputs=[json.loads((d/"identity.json").read_text()) for d in (direct,native)]
        assert all(x["input_sha256_before"]==x["input_sha256_after"]==sha(inputfile) for x in inputs)
        res={"driver":driver,"historical_build":tree,"input_sha256":inputs[0]["input_sha256_before"],
             "verified_after_both_runs":True,"original_binary_sha256":inputs[0]["binary_sha256"],"package_sha256":inputs[1]["binary_sha256"],
             "original_report":orig_counts,"native_report":tally,"report_matches":orig_counts==tally,"all_records":entire}
        if ancient and not keys:
            counts=Counter({"minimum_overlap":11,"minimum_length":30,"eligible_merged":0,"merged_clusters":0,
                            "below_overlap":0,"below_length":0,"below_both":0})
            sel=compare(selection(source,inputfile,counts),bam(native/"eligible-merged.bam"))
            with (native/"study-filter.tsv").open() as f:
                selected={k:int(v) for k,v in next(csv.DictReader(f,delimiter="\t")).items()}
            res.update(selected_records=sel,source_selection_counts=dict(counts),native_selection_counts=selected,
                       selection_metrics_match=dict(counts)==selected)
        results[name]=res
    ok=all(r["all_records"]["matching"] and r["report_matches"] and r.get("selection_metrics_match",True)
           and r.get("selected_records",{}).get("matching",True) for r in results.values())
    out={"status":"PASS" if ok else "DIFFERENCES","method":"Compared input order and all 11 SAM fields including every read name, base, Phred score, paired/mapping flags, CIGAR and mate fields. Compared typed auxiliary tag sets including the exact physical FF type. Normalized equivalent integer widths for other tags and compared the reference dictionary and study-selection tallies. Header PG lines, derived bin, compression and auxiliary tag ordering excluded.","historical_clock":"UTC 2000-01-01 00:00:00 fixed; native glibc rand-compatible seed 0","profiles":results}
    with args.output.open("x") as f:json.dump(out,f,indent=2);f.write("\n")
    print(out["status"],len(results),"profiles")
    if not ok:raise SystemExit(1)

if __name__=="__main__":main()
