"""Extract bounded, allele-labelled source scores from the author's actual v1 distributions."""
import concurrent.futures
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import struct
import subprocess
import sys
import urllib.parse
import urllib.request
import zlib

ROOT=Path(sys.argv[1]).resolve()
REF=ROOT/"refs"
DATA=ROOT/"data"
DATA.mkdir(exist_ok=True)
BASE="https://drive.usercontent.google.com/download?"
OLD_FOLDER="https://drive.google.com/drive/folders/1VgElaru3k4Hrgog7HX31lInQ5FfbFamD"
IDs={"addAF":"0Byvs2ppGNyXlNkxfME42NE9MRmc","noAF":"0Byvs2ppGNyXlN0xvSzA4LUgybzg",
     "GRCh37":"1WCXmNoGO6-tVZF1pqXYxcE1YFlS9rDR4","GRCh37.tbi":"1Kr7Pu7a8gY_Ti-aQICdV0iO51_5aPaSC",
     "GRCh38":"1TcRxedFOuLwDvenWxo4pPVN8STqy-s7W","GRCh38.tbi":"1bAjs_i0LEsAc3Ht_SaqnCmz3sgOU9Bwb"}
transport=[]
def url(k,link=None):
    params=dict(id=IDs[k],export="download",confirm="t")
    if link is not None:params["resourcekey"]=link
    return BASE+urllib.parse.urlencode(params)
def fetch(k,first,last,link=None):
    loc=url(k,link)
    req=urllib.request.Request(loc,headers={"Range":"bytes=%d-%d"%(first,last)})
    with urllib.request.urlopen(req,timeout=60) as r:
        cr=r.headers.get('Content-Range','')
        m=re.fullmatch(r'bytes (\d+)-(\d+)/(\d+)',cr)
        if r.status!=206 or not m or int(m[1])!=first or int(m[2])>last:
            raise IOError("Expected bounded source response for "+k+", got "+cr)
        size=int(m[2])-first+1
        buf=r.read(size+1)
        assert len(buf)==size
    transport.append(dict(source_id=IDs[k],first=first,last=int(m[2]),object_bytes=int(m[3]),bytes=size,
                          sha256=hashlib.sha256(buf).hexdigest()))
    return buf

def bgzf_lines(buf,skip=0):
    chunks=[]
    while len(buf)>=18 and buf.startswith(b"\x1f\x8b"):
        s=struct.unpack_from("<H",buf,16)[0]+1
        if len(buf)<s:break
        chunks.append(zlib.decompress(buf[:s],31))
        buf=buf[s:]
    block=b"".join(chunks)[skip:]
    # Exclude the trailing partial record (including complete fields without an LF).
    return [r.decode() for r in block.rpartition(b"\n")[0].split(b"\n") if r]
def tar_prefix(which,keys):
    raw=fetch(which,0,262143,keys[IDs[which]])
    tar=zlib.decompressobj(31).decompress(raw)
    cur=0
    while cur+512<len(tar):
        hdr=tar[cur:cur+512];name=hdr[:100].rstrip(b"\0").decode();size=int(hdr[124:136].strip(b" \0"),8)
        if name.endswith(".gz") and "/._" not in name:
            return name,bgzf_lines(tar[cur+512:cur+512+size])
        cur+=512+((size+511)//512)*512
    raise ValueError("The expected prefix member is missing")

def linear_index(blob):
    f=io.BytesIO(gzip.decompress(blob))
    assert f.read(4)==b"TBI\1"
    n,_,_,_,_,_,_,ln=struct.unpack("<8i",f.read(32))
    names=f.read(ln).rstrip(b"\0").decode().split("\0")
    out={}
    for name in names:
        nbin,=struct.unpack("<i",f.read(4))
        for _ in range(nbin):
            _,nc=struct.unpack("<Ii",f.read(8));f.seek(nc*16,1)
        ni,=struct.unpack("<i",f.read(4))
        out[name]=struct.unpack("<%dQ"%ni,f.read(ni*8))
    assert len(out)==n
    return out

def indexed(which,chrom,first,last):
    idx=linear_index(fetch(which+".tbi",0,1048575))
    ptr=idx[chrom][(first-1)>>14]
    if ptr==0:raise RuntimeError("No linear offset for selected interval")
    left=ptr>>16
    records=bgzf_lines(fetch(which,left,left+524287),ptr & 65535)
    selected=[]
    past=False
    for row in records:
        a=row.split("\t")
        if len(a)!=5 or a[0].startswith("#"):continue
        if a[0]!=chrom:continue
        p=int(a[1])
        if first<=p<=last:selected.append(row)
        if p>last:past=True;break
    assert past and selected,(which,chrom,first,last,len(selected))
    return selected

def output(name,header,rows):
    dest=DATA/(name+".tsv.gz")
    content=(header+"\n"+"\n".join(rows)+"\n").encode()
    dest.write_bytes(subprocess.check_output(["bgzip","-c"],input=content))
    subprocess.run(["tabix","-f","-s","1","-b","2","-e","2",str(dest)],check=True)
    return dict(path=str(dest.relative_to(ROOT)),records=len(rows),sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),
                first=rows[0].split("\t")[:2],last=rows[-1].split("\t")[:2])

def bounded(rows,chrom,first,last):
    return [row for row in rows if not row.startswith("#") and row.split("\t")[0]==chrom and first<=int(row.split("\t")[1])<=last]
def main():
    text=urllib.request.urlopen(OLD_FOLDER,timeout=30).read().decode().replace("\\/","/").replace("\\\\u003d","=").replace("\\\\u0026","&")
    keys=dict(re.findall(r"https://drive.google.com/file/d/([^/]+)/view\?usp=drivesdk&resourcekey=([A-Za-z0-9_-]+)",text))
    name,raw=tar_prefix("addAF",keys)
    add=bounded(raw[1:],"13",19748003,19760000)
    assert name.endswith("BayesDel_170824_addAF_chr13.gz") and max(int(r.split("\t")[1]) for r in raw[1:])>19760000
    old,no9=tar_prefix("noAF",keys)
    no9=bounded(no9[1:],"9",14807,25000)
    no=indexed("GRCh37","13",19748003,19760000)
    assert [r.rsplit("\t",1)[0] for r in add]==[r.rsplit("\t",1)[0] for r in no]
    corr9=indexed("GRCh37","9",14807,25000)
    assert corr9==no9
    no38=indexed("GRCh38","13",19173700,19204000)
    m=[]
    for label,head,rows in [("GRCh37-addAF",raw[0],add),("GRCh37-noAF",raw[0].replace("addAF","noAF"),no),
                            ("GRCh37-chr9-noAF",raw[0].replace("addAF","noAF"),corr9),
                            ("GRCh38-noAF",raw[0].replace("addAF","noAF"),no38)]:
        m.append(output(label,head,rows))
    (DATA/"queries.tsv").write_text("chrom\tpos\tref\talt\tid\n"+"".join("\t".join(s.split("\t")[:4])+ "\tvar"+str(i+1)+"\n" for i,s in enumerate(add)))
    (DATA/"queries-grch38.tsv").write_text("chrom\tpos\tref\talt\tid\n"+"".join("\t".join(s.split("\t")[:4])+ "\tvar"+str(i+1)+"\n" for i,s in enumerate(no38)))
    result=dict(status="PASS",build="170824",sources=IDs,original_grch37_tar_members=[name,old],
                matching_original_noAF_chr9_records=len(no9),source_slices=m,range_responses=transport)
    (ROOT/"ORIGINAL-SOURCE.json").write_text(json.dumps(result,indent=2)+"\n")
if __name__=="__main__":main()
