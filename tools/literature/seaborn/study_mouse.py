"""Read only mouse metadata columns from the immutable Zenodo H5AD using verified HTTP ranges."""
import argparse,collections,csv,io,json,os,sys,time,urllib.request
from pathlib import Path
import h5py
import numpy as np

class Remote(io.RawIOBase):
    def __init__(self,url,size):
        self.url=url;self.size=size;self.pos=0;self.cache={};self.requests=0;self.bytes=0
    def seekable(self):return True
    def readable(self):return True
    def tell(self):return self.pos
    def seek(self,n,whence=0):
        self.pos=[0,self.pos,self.size][whence]+n;return self.pos
    def read(self,n=-1):
        if n<0:n=self.size-self.pos
        unit=128*1024;end=min(self.size,self.pos+n);parts=[]
        while self.pos<end:
            k=self.pos//unit
            if k not in self.cache:
                lo=k*unit;hi=min(lo+unit*max(1,min(16, (end-lo+unit-1)//unit)),self.size)-1
                for trial in range(5):
                    try:
                        req=urllib.request.Request(self.url,headers={"Range":f"bytes={lo}-{hi}","User-Agent":"OmicsMatic-research"})
                        with urllib.request.urlopen(req,timeout=45) as r:
                            assert r.status==206 and r.headers["Content-Range"]==f"bytes {lo}-{hi}/{self.size}"
                            buf=r.read();assert len(buf)==hi-lo+1
                        break
                    except OSError:
                        if trial==4:raise
                        time.sleep(1+trial)
                self.requests+=1;self.bytes+=len(buf)
                for off in range(0,len(buf),unit):self.cache[k+off//unit]=buf[off:off+unit]
            take=min(unit-self.pos%unit,end-self.pos)
            parts.append(self.cache[k][self.pos%unit:self.pos%unit+take]);self.pos+=take
        return b"".join(parts)
    def readinto(self,b):
        s=self.read(len(b));b[:len(s)]=s;return len(s)

def column(obs,name):
    x=obs[name]
    def text(arr):return np.array([v.decode() if isinstance(v,bytes) else str(v) for v in arr],dtype=object)
    if isinstance(x,h5py.Group):
        categories=text(x["categories"][:]);codes=x["codes"][:];assert np.all(codes>=0);return categories[codes]
    if x.dtype.kind in "OUS":return text(x[:])
    return x[:]

def run(meta,out,dataset):
    source=next(x for x in meta["files"] if x["key"]==dataset)
    reader=Remote(source["links"]["self"],source["size"])
    with h5py.File(reader,"r") as f:
        obs=f["obs"];names=list(obs);print("available obs fields",names,flush=True)
        cols={k:column(obs,k) for k in ["age","mouse_id","celltype","clusters"] if k in obs}
        for name in names:
            if "pred" in name.lower() or "clock" in name.lower():print("prediction candidate",name,flush=True)
        assert all(k in cols for k in ["age","mouse_id","celltype"])
        n=len(cols["age"]);mask=np.ones(n,dtype=bool)
        if "clusters" in cols:mask &= cols["clusters"]!="1"
        mask &= ~np.isin(cols["mouse_id"],["89","67"])
        counts=collections.Counter(zip(cols["age"][mask],cols["mouse_id"][mask],cols["celltype"][mask]))
        allcts=sorted({str(c) for _,_,c in counts})
        agect=collections.Counter();aget=collections.Counter();mice=collections.defaultdict(set)
        for (age,mouse,ct),count in counts.items():
            agect[float(age),ct]+=count;aget[float(age)]+=count;mice[float(age)].add(str(mouse))
        with (out/"P009-composition.tsv").open("w",newline="") as h:
            w=csv.writer(h,delimiter="\t",lineterminator="\n");w.writerow(["age","cell_type","cells","all_cells","proportion","mice"])
            for age in sorted(aget):
                for ct in allcts:w.writerow([age,ct,agect[age,ct],aget[age],agect[age,ct]/aget[age],len(mice[age])])
        res=dict(file=dataset,source_size=source["size"],source_checksum=source.get("checksum"),metadata_fields=names,
                 source_cells=n,selected_cells=int(mask.sum()),ages=len(aget),mice=len(set().union(*mice.values())),cell_types=len(allcts),
                 requests=reader.requests,range_payload_bytes=reader.bytes,applied_mouse_exclusions=sorted(set(cols["mouse_id"])&{"89","67"}),
                 excluded_cluster_present="clusters" in cols)
    (out/"P009-metadata.json").write_text(json.dumps(res,indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("zenodo",type=Path);p.add_argument("out",type=Path);p.add_argument("--dataset",default="aging_coronal.h5ad");a=p.parse_args()
    run(json.loads(a.zenodo.read_bytes()),a.out,a.dataset)
