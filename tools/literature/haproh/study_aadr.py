"""Retrieve only selected published ancient genomes by byte range from Harvard's v66.p1 TGENO release."""
import argparse,collections,csv,hashlib,json
from pathlib import Path
import h5py,numpy as np
import shutil, urllib.request

BASE="https://dataverse.harvard.edu/api/access/datafile/"
GENO_ID=13994829
SIZE=7117276654
FILES={"ind":(13994513,"19a434ac954bcd10dbb8dba1d1188a09"),"snp":(13994514,"50f66178fc81b8aa087cc4b135317e59")}
JANNO="https://raw.githubusercontent.com/poseidon-framework/aadr-archive/7406a4162bbde48dbae41dc8e68381a30ce0116e/AADR_v66_p1_1240K/AADR_v66_p1_1240K.janno"
JANNO_SHA="b29a825f0a1ae1dd8e14fcfeb06bcbf07301ebc7717e397fc975290df4be2ee2"
TARGETS={"RNI004.AG":"Ranis4","RNI087.AG":"Ranis87","RNI013.SG":"Ranis13.SG","ZKU002.SG":"ZlatyKun.SG_new",
         "ZKU002.AG.SG":"ZlatyKun_old","RNI080.AG":"Ranis12_constituent_RNI080","RNI081.AG":"Ranis12_constituent_RNI081","RNI085.AG":"Ranis12_constituent_RNI085",
         "Tianyuan.AG.BY.AA":"Tianyuan","Ust_Ishim.DG":"UstIshim","F6-620.AG.BY.AA":"BachoKiro_F6_620",
         "CC7-335.AG.BY.AA":"BachoKiro_CC7_335","BB7-240.AG.BY.AA":"BachoKiro_BB7_240","Oase1.AG.BY.AA":"Oase1"}
def sha(path,method="sha256"):
    with path.open("rb") as f:return hashlib.file_digest(f,method).hexdigest()
def source_files(stage):
    folder=stage/"aadr";folder.mkdir(exist_ok=True)
    for ext,(fileid,md5) in FILES.items():
        p=folder/("official."+ext)
        if not p.exists():
            with urllib.request.urlopen(urllib.request.Request(BASE+str(fileid),headers={"User-Agent":"OmicsMatic/0.4.1 public research data verification"}),timeout=90) as r,p.open("xb") as out:
                shutil.copyfileobj(r,out,4<<20)
        assert sha(p,"md5")==md5
    janno=folder/"janno"
    if not janno.exists():
        with urllib.request.urlopen(JANNO,timeout=90) as r,janno.open("xb") as out:shutil.copyfileobj(r,out,4<<20)
    assert sha(janno)==JANNO_SHA
    return folder
def readrange(start,end,etag=None):
    h={"Range":f"bytes={start}-{end}","User-Agent":"OmicsMatic/0.4.1 public research data verification"}
    if etag:h["If-Match"]=etag
    req=urllib.request.Request(BASE+str(GENO_ID)+"?format=original",headers=h)
    with urllib.request.urlopen(req,timeout=120) as r:
        assert r.status==206 and r.headers["Content-Range"]==f"bytes {start}-{end}/{SIZE}"
        b=r.read(end-start+2);assert len(b)==end-start+1
        if etag:assert r.headers["ETag"]==etag
        return b,r.headers["ETag"]
def build(root):
    folder=source_files(root)
    people=[line.split() for line in (folder/"official.ind").read_text().splitlines()]
    selected=[(i,r) for i,r in enumerate(people) if r[0] in TARGETS]
    assert len(selected)==len(TARGETS)
    header,etag=readrange(0,47);assert header.startswith(b"TGENO")
    n,m=map(int,header.split()[1:3]);stride=(m+3)//4
    assert n==len(people)==23089 and m==1233013 and SIZE==48+n*stride
    source=folder/"official.snp"
    positions={}
    for ch in range(1,23):
        with h5py.File(root/"refs/all1240"/f"chr{ch}.hdf5","r") as h:positions[ch]=set(map(int,h["variants/POS"][:]))
    indices=collections.defaultdict(list);out=root/"targets/P025-AADR";out.mkdir(mode=0o700)
    snps={ch:(out/f"chr{ch}.snp").open("x") for ch in positions}
    chr_array=np.empty(m,dtype=np.uint8)
    with source.open() as snp:
        for i,line in enumerate(snp):
            rs,ch,cm,bp,a1,a2=line.split();ch=int(ch);chr_array[i]=ch
            if ch in positions and int(bp) in positions[ch]:indices[ch].append(i);snps[ch].write(line)
    assert i+1==m
    for f in snps.values():f.close()
    calls=np.empty((len(selected),m),dtype=np.uint8);private={};receipts=[]
    metadata={r["Poseidon_ID"]:r for r in csv.DictReader((folder/"janno").open(),delimiter="\t") if r["Poseidon_ID"] in TARGETS}
    for j,(i,row) in enumerate(selected):
        start=48+i*stride;b,_=readrange(start,start+stride-1,etag)
        reread,_=readrange(start,start+stride-1,etag)
        assert reread==b
        v=np.frombuffer(b,dtype=np.uint8)
        calls[j]=np.column_stack([(v>>shift)&3 for shift in (6,4,2,0)]).ravel()[:m]
        key=row[0];meta=metadata[key];obs=int(np.count_nonzero(calls[j,chr_array<=22]<3))
        private[key]=dict(label=TARGETS[key],start=start,end=start+stride-1,sha256=hashlib.sha256(b).hexdigest(),
             called_autosomal=obs,metadata_1240k=int(meta["AADR_SNPs_1240k"]),info=meta["Publication"],ploidy=meta["Genotype_Ploidy"])
        receipts.append(dict(display=TARGETS[key],called_autosomal=obs,metadata_1240k=int(meta["AADR_SNPs_1240k"]),ploidy=meta["Genotype_Ploidy"]))
    with (out/"participants.json").open("x") as f:json.dump(private,f,indent=2)
    width=max(48,(len(selected)+3)//4);indtext="".join(" ".join(r)+"\n" for _,r in selected)
    for ch,idx in indices.items():
        pref=out/f"chr{ch}";pref.with_suffix(".ind").write_text(indtext)
        with pref.with_suffix(".geno").open("xb") as f:
            f.write(f"GENO {len(selected):7d} {len(idx):7d} 0 0".encode().ljust(width,b"\0"))
            for offset in range(0,len(idx),8192):
                vals=calls[:,idx[offset:offset+8192]].T
                packed=np.zeros((len(vals),width),dtype=np.uint8)
                for k in range(4):
                    part=vals[:,k::4];packed[:,:part.shape[1]]|=part<<(6-2*k)
                f.write(packed.tobytes())
    report=dict(status="PASS",release="AADR v66.p1 1240K, Harvard Dataverse, DOI 10.7910/DVN/FFIDCW",source_id=GENO_ID,
                source_bytes=SIZE,source_etag=etag,source_tgeno_header_sha256=hashlib.sha256(header).hexdigest(),
                original_individuals=n,original_markers=m,poseidon_janno=dict(source=JANNO,sha256=JANNO_SHA),private_sample_ranges_verified_twice=len(selected),
                fetched_genotype_payload_bytes_per_read=len(selected)*stride,published_target_names=[row["display"] for row in receipts],
                exact_supported_autosomal_metadata_counts=sum(row["called_autosomal"]==row["metadata_1240k"] for row in receipts),
                metadata=[dict(file=e,id=i,md5=h,sha256=sha(folder/("official."+e))) for e,(i,h) in FILES.items()],
                note="The sample-major TGENO layout permits targeted retrieval. Both fetches of every sample record agreed. The complete 7.12-GB genotype payload was not downloaded or locally rehashed.")
    with (root/"publication/STUDY-AADR.json").open("x") as f:json.dump(report,f,indent=2);f.write("\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("root",type=Path);build(p.parse_args().root)
