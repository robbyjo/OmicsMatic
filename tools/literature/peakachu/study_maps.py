"""Export a complete human cis chromosome from a released multiresolution 4DN Cooler using verified HTTP ranges."""
import argparse
import hashlib
import io
import json
import os
from collections import OrderedDict
from pathlib import Path

import cooler
import h5py
import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

PORTAL="https://data.4dnucleome.org"
STUDIES={
    "HFF-HiC": ("4DNESNMAAN97","4DNFIAVXXO55",10000),
    "H1-HiC": ("4DNESX75DD7R","4DNFI82R42AD",10000),
    "HFF-PLAC": ("4DNESIF5UIQE","4DNFI9REIU8H",5000),
    "HFF-MicroC": ("4DNESWST3UBH","4DNFI9FVHJZQ",10000),
    "H1-MicroC": ("4DNES21D8SP8","4DNFI9GMP2J8",10000),
}


def sha(data):
    return hashlib.sha256(data).hexdigest()


class Ranges(io.RawIOBase):
    """Seekable 1 MiB block cache. Every response must have the same object ETag and declared size."""
    def __init__(self,session,url,size):
        self.http,self.url,self.size=session,url,size
        self.pos=0
        self.block=2**20
        self.cache=OrderedDict()
        self.etag=None
        self.ranges={}
    def seek(self,offset,whence=os.SEEK_SET):
        pos=offset+(0 if whence==os.SEEK_SET else self.pos if whence==os.SEEK_CUR else self.size)
        if pos<0:
            raise ValueError("Negative offset")
        self.pos=pos
        return pos
    def tell(self):
        return self.pos
    def seekable(self):
        return True
    def readable(self):
        return True
    def readinto(self,buf):
        todo=min(len(buf),self.size-self.pos)
        done=0
        while done<todo:
            block=self.pos//self.block
            start=block*self.block
            stop=min(self.size,start+self.block)-1
            if block not in self.cache:
                headers={"Range":f"bytes={start}-{stop}"}
                if self.etag:
                    headers["If-Match"]=self.etag
                r=self.http.get(self.url,headers=headers,timeout=90)
                r.raise_for_status()
                if r.status_code!=206 or r.headers.get("Content-Range")!=f"bytes {start}-{stop}/{self.size}" or len(r.content)!=stop-start+1:
                    raise IOError("Incomplete or unexpected range")
                if self.etag and r.headers["ETag"]!=self.etag:
                    raise IOError("Upstream object changed")
                self.etag=r.headers["ETag"]
                self.cache[block]=r.content
                self.ranges[start]=(len(r.content),sha(r.content))
                if len(self.cache)>48:
                    self.cache.popitem(last=False)
            b=self.cache[block]
            self.cache.move_to_end(block)
            offset=self.pos-start
            n=min(todo-done,len(b)-offset)
            buf[done:done+n]=b[offset:offset+n]
            self.pos+=n
            done+=n
        return done


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--assay",choices=STUDIES,required=True)
    p.add_argument("--chromosome",default="chr21")
    p.add_argument("--out",type=Path,required=True)
    args=p.parse_args()
    expt,accession,res=STUDIES[args.assay]
    args.out.mkdir(parents=True,exist_ok=False)
    http=requests.Session()
    http.mount("https://",HTTPAdapter(max_retries=Retry(total=4,backoff_factor=.5,status_forcelist=[429,500,502,503,504])))
    def portal(path):
        response=http.get(PORTAL+path,params={"format":"json"},timeout=60)
        response.raise_for_status()
        return response.json()
    emeta=portal(f"/experiment-set-replicates/{expt}/")
    assert accession in {r["accession"] for r in emeta["processed_files"]}
    pair,= [r for r in emeta["processed_files"] if ".pairs.gz" in r["display_title"]]
    qurl=portal(pair["@id"])["quality_metric"]["@id"]
    qc=portal(qurl)
    depth={k:qc[k] for k in ("Total reads","Trans reads","Cis reads (>20kb)","Short cis reads (<20kb)")}
    meta=portal(f"/files-processed/{accession}/")
    assert meta["genome_assembly"]=="GRCh38" and meta["file_format"]["file_format"]=="mcool"
    remote=Ranges(http,meta["open_data_url"],meta["file_size"])
    with h5py.File(remote,"r") as handle:
        group=handle[f"resolutions/{res}"]
        names=list(group["chroms/name"].asstr()[:])
        chrom=names.index(args.chromosome)
        length=int(group["chroms/length"][chrom])
        first,end=map(int,group["indexes/chrom_offset"][chrom:chrom+2])
        lo,hi=int(group["indexes/bin1_offset"][first]),int(group["indexes/bin1_offset"][end])
        ids1=group["pixels/bin1_id"][lo:hi]
        ids2=group["pixels/bin2_id"][lo:hi]
        counts=group["pixels/count"][lo:hi]
        cis=(ids2<end)&(ids2>=first)
        a,b,c=ids1[cis]-first,ids2[cis]-first,counts[cis]
        st,en=(group["bins/"+k][first:end] for k in ("start","end"))
        wt=group["bins/weight"][first:end] if "weight" in group["bins"] else None
        assert np.all(a<=b) and (a>=0).all() and (b<end-first).all() and (c>0).all()
        assert st[0]==0 and en[-1]==length and np.array_equal(st[1:],en[:-1])
    bins=pd.DataFrame(dict(chrom=args.chromosome,start=st,end=en))
    if wt is not None:
        bins["weight"]=wt
    # Some original Micro-C sparse rows are ordered by bin1 alone. Cooler canonicalizes both indices.
    order=np.lexsort((b,a))
    reordered=int(np.count_nonzero(order!=np.arange(len(a))))
    a,b,c=a[order],b[order],c[order]
    assert not np.any((a[1:]==a[:-1]) & (b[1:]==b[:-1]))
    arrays={"pixels/bin1_id":a,"pixels/bin2_id":b,"pixels/count":c,"bins/start":st,"bins/end":en}
    if wt is not None:
        arrays["bins/weight"]=wt
    pixels=pd.DataFrame(dict(bin1_id=a,bin2_id=b,count=c))
    output=args.out/"chr.cool"
    cooler.create_cooler(str(output),bins,pixels,ordered=True,assembly="GRCh38",dtypes={"count":c.dtype})
    # Normalize only the generated file timestamp, retaining the exact measured source bin weights.
    with h5py.File(output,"r+") as h:
        h.attrs["creation-date"]="1970-01-01T00:00:00"
        for k,expected in arrays.items():
            assert np.array_equal(h[k][:],expected,equal_nan=True),k
    rec=dict(assay=args.assay,assembly="GRCh38",experiment=expt,accession=accession,url=remote.url,
        portal_md5=meta["md5sum"],portal_bytes=remote.size,s3_etag=remote.etag,
        resolution=res,chromosome=args.chromosome,chromosome_length=length,bin_interval=[first,end],
        pixel_interval_for_all_second_chromosomes=[lo,hi],bins=len(bins),cis_pixels=len(c),
        cis_raw_counts=int(c.sum()),finite_weight_bins=int(np.isfinite(wt).sum()) if wt is not None else None,
        source_rows_reordered=reordered,source_has_weight=wt is not None,
        measured_cis_depth_qc=depth,depth_qc_source=PORTAL+qurl,
        retained_bin_weight="Original genome-wide 4DN balancing weights" if wt is not None else "Absent in source; use raw counts",
        source_range_bytes=sum(v[0] for v in remote.ranges.values()),
        source_blocks=[dict(start=k,bytes=v[0],sha256=v[1]) for k,v in sorted(remote.ranges.items())],
        projection_bytes=output.stat().st_size,projection_sha256=sha(output.read_bytes()),
        map_semantic_sha256={k:sha(np.ascontiguousarray(v).tobytes()) for k,v in arrays.items()})
    (args.out/"map.json").write_text(json.dumps(rec,indent=2)+"\n")
    print(args.assay,len(c),int(c.sum()),output.stat().st_size,flush=True)


if __name__=="__main__":
    main()
