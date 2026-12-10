"""Extract 8 Mb of measured chromosome 6 contacts around P013 Fig. 4c with original MACS2 peak tracks."""
import argparse
import gzip
import hashlib
import io
import json
import os
from collections import OrderedDict
from pathlib import Path
from urllib.parse import quote

import cooler
import h5py
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE201nnn/GSE201852/suppl/"
AUTHOR = "https://git.ecdf.ed.ac.uk/api/v4/projects/13460/repository/files/"
COMMIT = "d92ddfe98a2a8c8b1adf55956ef4d4d85349614b"
PEAKS = ["OSKM48hrOCT4_peaks.broadPeak","OSKM48hrSOX2_peaks.broadPeak","OSKM48hrKLF4_peaks.broadPeak","OSKM48hrallOSKM_merge.broadPeak"]
START, END, RES = 118500000, 126500000, 1000
FIGURE = [122530505,122829920]


def sha(b):
    return hashlib.sha256(b).hexdigest()


class RangeFile(io.RawIOBase):
    """Read fixed HTTP ranges of one NCBI object and validate Last-Modified, byte count and source size on every request."""
    def __init__(self,url):
        self.s=requests.Session()
        self.s.mount("https://",HTTPAdapter(max_retries=Retry(total=5,backoff_factor=.5,status_forcelist=[429,500,502,503,504])))
        self.url=url
        h=self.s.get(url,headers={"Range":"bytes=0-0"},timeout=45)
        h.raise_for_status()
        assert h.status_code==206 and len(h.content)==1
        self.total=int(h.headers["Content-Range"].split("/")[-1])
        self.modified=h.headers["Last-Modified"]
        self.at=0
        self.blocks=OrderedDict()
        self.hashes={}
    def seekable(self): return True
    def readable(self): return True
    def tell(self): return self.at
    def seek(self,offset,whence=os.SEEK_SET):
        pos=offset+(0 if whence==os.SEEK_SET else self.at if whence==os.SEEK_CUR else self.total)
        if pos<0:raise ValueError("Negative seek")
        self.at=pos
        return pos
    def readinto(self,buf):
        n=min(len(buf),self.total-self.at)
        done=0
        while done<n:
            block=self.at//1048576
            lo=block*1048576
            hi=min(lo+1048576,self.total)-1
            if block not in self.blocks:
                r=self.s.get(self.url,headers={"Range":f"bytes={lo}-{hi}","If-Unmodified-Since":self.modified},timeout=60)
                r.raise_for_status()
                if r.status_code!=206 or r.headers.get("Last-Modified")!=self.modified or r.headers.get("Content-Range")!=f"bytes {lo}-{hi}/{self.total}" or len(r.content)!=hi-lo+1:
                    raise IOError("Source or HTTP range changed")
                key=f"{lo}-{hi}"
                digest=sha(r.content)
                if key in self.hashes and self.hashes[key]!=digest:raise IOError("Source range bytes changed")
                self.hashes[key]=digest
                self.blocks[block]=r.content
                if len(self.blocks)>64:self.blocks.popitem(last=False)
            off=self.at-lo
            size=min(n-done,len(self.blocks[block])-off)
            buf[done:done+size]=self.blocks[block][off:off+size]
            self.at+=size
            done+=size
        return done


def prepare_map(condition,dest,start,end):
    url=GEO+f"GSE201852_{condition}_combined_MicroC.mm9.mapq_30.100.mcool"
    src=RangeFile(url)
    with h5py.File(src,"r") as parent:
        g=parent["resolutions/1000"]
        names=g["chroms/name"].asstr()[:].tolist()
        k=names.index("chr6")
        chrom_length=int(g["chroms/length"][k])
        assert int(g.attrs["bin-size"])==RES and start%RES==end%RES==0 and end<=chrom_length
        first=int(g["indexes/chrom_offset"][k])+start//RES
        last=first+(end-start)//RES
        st,en=(g["bins/"+key][first:last] for key in ["start","end"])
        assert st[0]==start and en[-1]==end and np.array_equal(st[1:],en[:-1])
        i,j=int(g["indexes/bin1_offset"][first]),int(g["indexes/bin1_offset"][last])
        a,b,c=(g["pixels/"+key][i:j] for key in ["bin1_id","bin2_id","count"])
        keep=(b>=first)&(b<last)
        a,b,c=a[keep]-first,b[keep]-first,c[keep]
        assert np.all(a<=b) and np.all(c>0) and np.all(a>=0)
        ss=np.lexsort((b,a));a,b,c=a[ss],b[ss],c[ss]
        assert not np.any((a[1:]==a[:-1]) & (b[1:]==b[:-1]))
    bins=pd.DataFrame({"chrom":"chr6","start":st-start,"end":en-start})
    pixels=pd.DataFrame({"bin1_id":a,"bin2_id":b,"count":c})
    dst=dest/"source.mcool"
    cooler.create_cooler(str(dst)+"::/resolutions/1000",bins,pixels,ordered=True,assembly="mm9",dtypes={"count":c.dtype})
    with h5py.File(dst,"r+") as out:
        out.attrs["format"]="HDF5::MCOOL";out.attrs["format-version"]=2
        g=out["resolutions/1000"];g.attrs["creation-date"]="1970-01-01T00:00:00"
        for key,data in [("bin1_id",a),("bin2_id",b),("count",c)]:assert np.array_equal(g["pixels/"+key][:],data)
    with gzip.GzipFile(filename="",mode="wb",mtime=0,fileobj=(dest/"contacts.tsv.gz").open("wb")) as f:
        for i,j,n in zip(a,b,c):
            f.write(f"chr6\t{i*RES}\t{(i+1)*RES}\tchr6\t{j*RES}\t{(j+1)*RES}\t{n}\n".encode())
    (dest/"chrom.sizes").write_text(f"chr6\t{end-start}\n")
    report={"condition":condition,"genome":"mm9","source":url,"source_total_bytes":src.total,"source_last_modified":src.modified,
            "http_range_sha256":src.hashes,"source_chromosome":"chr6","source_interval_zero_based_half_open":[start,end],
            "paper_figure_4c_printed_interval":FIGURE,"projection":"Local coordinate = original mm9 position minus left edge. All cis raw nonzero pixels for this square are retained. The FitHiChIP coverage model uses raw counts.",
            "source_chromosome_length":chrom_length,"bins":len(bins),"all_nonzero_pixels":len(c),"all_raw_contacts":int(c.sum()),
            "nonzero_off_diagonal_pixels":int(np.sum(a!=b)),"eligible_distance_pixels":int(np.sum((b-a>=1)&(b-a<=2000))),
            "projection_sha256":sha(dst.read_bytes()),"contact_table_sha256":sha((dest/"contacts.tsv.gz").read_bytes())}
    (dest/"map.json").write_text(json.dumps(report,indent=2)+"\n")


def prepare_peaks(dest,start,end):
    report={}
    for name in PEAKS:
        url=AUTHOR+quote(name,safe="")+"/raw"
        r=requests.get(url,params={"ref":COMMIT},timeout=90);r.raise_for_status()
        original=r.content
        selected=[]
        for line in original.decode().splitlines():
            v=line.split("\t")
            if v[0]=="chr6" and int(v[2])>start and int(v[1])<end:
                v[1:3]=[str(max(int(v[1]),start)-start),str(min(int(v[2]),end)-start)]
                selected.append("\t".join(v))
        assert selected
        data=("\n".join(selected)+"\n").encode();(dest/name).write_bytes(data)
        report[name]={"source":r.url,"original_rows":len(original.splitlines()),"original_bytes":len(original),
                      "original_sha256":sha(original),"region_rows":len(selected),"output_sha256":sha(data)}
    (dest/"peaks.json").write_text(json.dumps(report,indent=2)+"\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["MEF","mESC","peaks"])
    p.add_argument("--start",type=int,default=START);p.add_argument("--end",type=int,default=END)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    if a.action=="peaks": prepare_peaks(a.out,a.start,a.end)
    else: prepare_map(a.action,a.out,a.start,a.end)


if __name__=="__main__":
    main()
