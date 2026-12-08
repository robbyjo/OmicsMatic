"""Measure file layout and historical processing in bounded original human study BAM prefixes."""
import argparse,collections,concurrent.futures,gzip,hashlib,json,os,struct,subprocess,time,zlib
from pathlib import Path
import requests
BASE="https://download.cncb.ac.cn/gsa-human/HRA008688/"
EFTP="https://ftp.sra.ebi.ac.uk/"
def sha(x):return hashlib.sha256(x).hexdigest()
def request(url,limit,timeout=15):
    with requests.get(url,headers={"Range":f"bytes=0-{limit-1}","Accept-Encoding":"identity"},stream=True,timeout=(9,timeout)) as r:
        r.raise_for_status();assert r.status_code in (200,206)
        if r.status_code==206:assert r.headers["Content-Range"].startswith("bytes 0-")
        data=r.raw.read(limit);assert len(data)>100
        return data,dict(source=url,bytes=len(data),sha256=sha(data),http_status=r.status_code,content_range=r.headers.get("Content-Range"),etag=r.headers.get("ETag"))
def decode(data,cap=32<<20):
    parts=[];total=0
    while data and total<cap:
        z=zlib.decompressobj(31);b=z.decompress(data,cap-total);parts.append(b);total+=len(b)
        data=z.unused_data
    return b"".join(parts)
def bam_records(data):
    assert data[:4]==b"BAM\1";n,=struct.unpack_from("<i",data,4);header=data[8:8+n].decode();o=8+n
    refs,=struct.unpack_from("<i",data,o);o+=4
    for _ in range(refs):
        m,=struct.unpack_from("<i",data,o);o+=8+m
    reads=[]
    while o+4<=len(data):
        n,=struct.unpack_from("<i",data,o);o+=4
        if o+n>len(data):break
        assert n>=32
        b=data[o:o+n];o+=n;flags=struct.unpack_from("<H",b,14)[0];name_len=b[8];length,=struct.unpack_from("<i",b,16)
        name=b[32:32+name_len-1].decode("ascii");reads.append((flags,length,name))
    return header,refs,reads
def analyze(root,paper,run,url,limit=256<<10):
    dest=root/"prefixes"/paper;dest.mkdir(parents=True,exist_ok=True);fn=dest/(run+".bgzf-prefix")
    if fn.exists():
        desc=json.loads((dest/(run+".json")).read_bytes());b=fn.read_bytes();assert sha(b)==desc["source"]["sha256"];return desc
    data,meta=request(url,limit,18);header,refs,reads=bam_records(decode(data))
    assert reads
    first={name for flag,n,name in reads if flag&64};second={name for flag,n,name in reads if flag&128}
    counts=collections.Counter(flag for flag,n,k in reads);ln=collections.Counter(n for f,n,k in reads)
    info=dict(run=run,paper=paper,source=meta,reference_dictionary=refs,complete_records=len(reads),
            paired_flags=sum(bool(f&1) for f,n,k in reads),unmapped_flags=sum(bool(f&4) for f,n,k in reads),
            complete_mate_names=len(first&second),raw_lengths=sorted(ln.items())[:12],flag_counts=dict(counts),
            program_lines=[s for s in header.splitlines() if s.startswith("@PG")],
            comment_mentions=[w for w in ("leehom","merged","adapter") if w in header.lower()])
    fn.write_bytes(data);(dest/(run+".json")).write_text(json.dumps(info,indent=2));return info
def main(root,all_runs=False):
    j=json.loads((root/"p025-ena.json").read_bytes());todo=[]
    for r in j:
        if len(r["fastq_ftp"].split(";"))==3:
            url=next(u for u in r["submitted_ftp"].split(";") if u.endswith(".bam"))
            todo.append(("P025",r["run_accession"],"https://"+url))
    text=(root/"p071-md5sum.txt").read_bytes();assert sha(text)=="aeba346bbdefe01baf25ee54f4a036d49143d5517b2b8dc5ab3ca03a77e843a6"
    refs=[line.split()[-1].decode().split("/")[-1][:-4] for line in text.splitlines()]
    assert len(refs)==396
    for idx in (range(len(refs)) if all_runs else sorted({*range(8),*range(0,len(refs),15),len(refs)-1})):
        run=refs[idx];todo.append(("P071",run,BASE+run+"/"+run+".bam"))
    with concurrent.futures.ThreadPoolExecutor(max_workers=10) as ex:
        jobs={ex.submit(analyze,root,*r,64<<10 if all_runs else 256<<10):r for r in todo}
        for future in concurrent.futures.as_completed(jobs):
            paper,run,url=jobs[future]
            try:
                r=future.result();print(paper,run,r["complete_records"],r["paired_flags"],r["complete_mate_names"],r["unmapped_flags"],len(r["program_lines"]),flush=True)
            except Exception as e:print("unavailable",paper,run,type(e).__name__,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);p.add_argument("--all",action="store_true");a=p.parse_args();main(a.root,a.all)
