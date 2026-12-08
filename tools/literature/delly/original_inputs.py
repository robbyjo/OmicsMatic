"""Extract only specified human chr21 WGS intervals from the public HCC1954 matched BAMs."""
import argparse
import concurrent.futures
import gzip
import hashlib
import http.server
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import threading
import requests

BASE="https://cf.10xgenomics.com/samples/genome/2.1.0/"
SAMPLES=["HCC1954T_WGS_210","HCC1954N_WGS_210"]
FA_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/chromosomes/chr21.fa.gz"
# Producer deletion sites and wider measured flanks for DELLY's regional insert-size model.
REGIONS=[(10830000,11070000),(27850000,28190000),(40440000,40570000),(46640000,46765000),(46870000,46990000)]
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def upstream(s,suffix):return BASE+s+"/"+s+suffix
def get(f,url):
    if not f.exists():
        r=requests.get(url,timeout=90);r.raise_for_status();f.write_bytes(r.content)
def sampler(s,root):
    """HTSlib issues open-ended GETs; the data server requires bounded HTTP ranges.
    A localhost-only fixed-source adapter translates transport requests without changing payload bytes.
    """
    human=root/"human";suffix="_phased_possorted_bam.bam";url=upstream(s,suffix)
    resp=requests.get(url,headers={"Range":"bytes=0-0"},timeout=30)
    match=re.fullmatch(r"bytes 0-0/([0-9]+)",resp.headers.get("Content-Range",""))
    assert resp.status_code==206 and len(resp.content)==1 and match
    size=int(match.group(1));taken=[];block=512*1024
    class Proxy(http.server.BaseHTTPRequestHandler):
        protocol_version="HTTP/1.0"
        def log_message(self,*x):pass
        def do_HEAD(self):
            if self.path!="/reads.bam":return self.send_error(404)
            self.send_response(200);self.send_header("Content-Length",str(size));self.send_header("Accept-Ranges","bytes");self.end_headers()
        def do_GET(self):
            if self.path!="/reads.bam":return self.send_error(404)
            hdr=self.headers.get("Range");a=0;b=size-1
            if hdr:
                rg=re.fullmatch(r"bytes=(\d+)-(\d*)",hdr)
                if not rg:return self.send_error(416)
                a=int(rg[1]);b=int(rg[2]) if rg[2] else b
            self.send_response(206 if hdr else 200);self.send_header("Content-Type","application/octet-stream")
            self.send_header("Accept-Ranges","bytes");self.send_header("Content-Length",str(b-a+1))
            if hdr:self.send_header("Content-Range",f"bytes {a}-{b}/{size}")
            self.end_headers()
            try:
                while a<=b:
                    end=min(b,a+block-1)
                    with requests.get(url,headers={"Range":f"bytes={a}-{end}"},timeout=45) as origin:
                        assert origin.status_code==206 and origin.headers.get("Content-Range")==f"bytes {a}-{end}/{size}"
                        raw=origin.content;assert len(raw)==end-a+1
                    taken.append(len(raw));self.wfile.write(raw);a=end+1
            except (BrokenPipeError,ConnectionResetError):pass
    server=http.server.ThreadingHTTPServer(("127.0.0.1",0),Proxy);server.daemon_threads=True
    worker=threading.Thread(target=server.serve_forever,daemon=True);worker.start()
    bai=human/(s+suffix+".bai")
    try:
        path="http://127.0.0.1:"+str(server.server_port)+"/reads.bam"
        region_file=human/"windows.bed"
        dest=human/(s+".source.bam")
        with (human/(s+".transport.log")).open("w") as log:
            subprocess.run(["samtools","view","--no-PG","-M","-L",str(region_file),"-b","-o",str(dest),"-X",path,str(bai)],
                           check=True,timeout=900,stderr=log)
    finally:server.shutdown();server.server_close();worker.join(5)
    # Only chr21 and same-chromosome/unmapped mates can be represented by a chr21 reference.
    # SAM in memory stays on the authorized host; all original coordinates, RGs and optional fields are preserved.
    src=subprocess.Popen(["samtools","view","--no-PG","-h",str(dest)],stdout=subprocess.PIPE,text=True)
    final=human/(s+".chr21.bam")
    wr=subprocess.Popen(["samtools","view","--no-PG","-b","-o",str(final),"-"],stdin=subprocess.PIPE,text=True)
    keep=discard=0;ids=set();nchrom=0
    for line in src.stdout:
        if line.startswith("@"):
            if line.startswith("@SQ") and "\tSN:chr21\t" not in line:continue
            if line.startswith("@SQ"):nchrom+=1;assert "\tLN:48129895" in line
            if line.startswith("@RG"):ids.update(v[3:] for v in line.rstrip().split("\t") if v.startswith("SM:"))
        else:
            f=line.split("\t",8);assert f[2]=="chr21"
            if f[6] not in ("=","*","chr21"):discard+=1;continue
            keep+=1
        wr.stdin.write(line)
    src.stdout.close();wr.stdin.close()
    assert wr.wait()==0 and src.wait()==0 and nchrom==1 and len(ids)==1 and keep>10000
    subprocess.run(["samtools","index",str(final)],check=True)
    return dict(source=url,full_bam_bytes=size,range_transfer_bytes=sum(taken),sample=next(iter(ids)),records_retained=keep,
                interchromosomal_mate_records_omitted=discard,source_extract_sha256=sha(dest),analysis_bam_sha256=sha(final))
def main():
    arg=argparse.ArgumentParser();arg.add_argument("root",type=Path);o=arg.parse_args();r=o.root.resolve();os.umask(0o077)
    human=r/"human";ref=r/"references";human.mkdir(parents=True,exist_ok=True);ref.mkdir(exist_ok=True)
    get(ref/"hg19.chr21.fa.gz",FA_URL)
    if not (ref/"chr21.fa").exists():
        with gzip.open(ref/"hg19.chr21.fa.gz","rb") as i,(ref/"chr21.fa").open("wb") as out:shutil.copyfileobj(i,out)
    subprocess.run(["samtools","faidx",str(ref/"chr21.fa")],check=True)
    assert sha(ref/"chr21.fa")=="33f1357172a6265bb6fb82c7368e7e7efca11c303ca2e6cc25d70f6b44c5821a"
    for s in SAMPLES:
        for ext in ["_phased_possorted_bam.bam.bai","_dels.vcf.gz","_large_svs.vcf.gz"]:
            get(human/(s+ext),upstream(s,ext))
    (human/"windows.bed").write_text("".join(f"chr21\t{a-1}\t{b}\n" for a,b in REGIONS))
    with concurrent.futures.ThreadPoolExecutor(2) as pool:res=list(pool.map(lambda s:sampler(s,r),SAMPLES))
    (human/"bams.tsv").write_text("sample_id\tbam\n"+"".join(f"{row['sample']}\t{s}.chr21.bam\n" for s,row in zip(SAMPLES,res)))
    (human/"roles.tsv").write_text("".join(f"{row['sample']}\t{label}\n" for row,label in zip(res,["tumor","control"])))
    report=dict(status="PASS",dataset="10x Genomics HCC1954 tumor and matched HCC1954BL; Long Ranger 2.1.0 public linked-read dataset",
                assembly="refdata-hg19-2.1.0, UCSC hg19 chr21; genomic coordinates preserved",windows=REGIONS,samples=res)
    (r/"ORIGINAL-INPUTS.json").write_text(json.dumps(report,indent=2)+"\n")
    print([(x["sample"],x["records_retained"],x["range_transfer_bytes"]) for x in res])
if __name__=="__main__":main()
