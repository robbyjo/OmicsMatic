"""Subset public original study calls into chromosome-specific packed EIGENSTRAT panels for hapROH."""
import argparse, collections, hashlib, json, re
from pathlib import Path
import h5py, numpy as np, openpyxl

OMIX=Path.home()/".local/share/omicsmatic/studies/admixtools/P071-OMIX007494"
EDMOND=Path.home()/".local/share/omicsmatic/studies/admixtools/P025-Edmond"
RANIS="all_ind.manifesto.no_sing"
GENOME=dict(P071=("OMIX007494-01.geno","OMIX007494-03.snp","OMIX007494-05.ind"),P025=tuple(RANIS+e for e in (".geno",".snp",".ind")))
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def s14(path):
    w=openpyxl.load_workbook(path,read_only=True,data_only=True)
    raw=list(w["S1.Sample info."].values)[2:];s1={r[0]:r[2] for r in raw if r[2]}
    rows=list(w["S14.ROH"].values);assert rows[1][:5]==("SampleID","SampleID2","Site","max_roh","SNPs")
    return s1,[(i,r) for i,r in enumerate(rows[2:],3) if isinstance(r[4],int)]
def build(stage,paper):
    root=OMIX if paper=="P071" else EDMOND
    gpath,spath,ipath=[root/n for n in GENOME[paper]]
    record=json.loads((root/"source-files.json").read_bytes())
    manifest=record["files"] if isinstance(record,dict) else record
    for p in (gpath,spath,ipath):assert sha(p)==next(x["sha256"] for x in manifest if x["name"]==p.name)
    people=[s.split() for s in ipath.read_text().splitlines()]
    unique_ids={r[0] for r in people};assert len(people)==len(unique_ids)
    metadata={}
    if paper=="P071":
        s1,rows=s14(stage/"shimao.xlsx");wanted=[]
        for index,r in rows:
            a=s1.get(r[0]);b=r[1] if r[1] in unique_ids else None
            assert a or b
            if a and b:assert a==b
            k=a or b
            assert k in unique_ids and k not in wanted
            wanted.append(k);metadata[k]=dict(table_row=index,snps=r[4],source_max=r[3],source_sum20=r[11],site=r[2])
        assert len(wanted)==171
    else:
        groups={"RNI013":"Ranis13.SG","ZKU002":"ZlatyKun.SG_new"}
        wanted=[r[0] for r in people if r[2] in groups]
        assert len(wanted)==len(groups)
        for r in people:
            if r[0] in wanted:metadata[r[0]]=dict(figure_label=groups[r[2]])
    ix=[i for i,r in enumerate(people) if r[0] in wanted]
    selected=[people[i] for i in ix]
    assert len(selected)==len(wanted)
    out=stage/"targets"/paper;out.mkdir(parents=True,mode=0o700)
    (out/"participants.json").write_text(json.dumps(metadata)+"\n")
    geno=np.memmap(gpath,mode="r",dtype=np.uint8).reshape(-1,len(people)+1)
    sites={}
    for ch in range(1,23):
        with h5py.File(stage/"refs/all1240"/f"chr{ch}.hdf5","r") as f:
            sites[ch]=set(map(int,f["variants/POS"][:]))
    by_chr={i:[] for i in range(1,23)};positions={i:set() for i in range(1,23)}
    writers={i:(out/f"chr{i}.snp").open("x") for i in range(1,23)}
    try:
        with spath.open() as snp:
            for i,line in enumerate(snp):
                rs,ch,cm,bp,a1,a2=line.split();ch=int(ch);bp=int(bp)
                if ch not in sites or bp not in sites[ch]:continue
                # Filtering by positions here only reduces I/O. Upstream checks allele orientation independently.
                assert bp not in positions[ch],(paper,ch,bp)
                positions[ch].add(bp);by_chr[ch].append(i);writers[ch].write(line)
        assert i+1==len(geno)
    finally:
        for f in writers.values():f.close()
    stats={}
    n=len(selected);width=max(48,(n+3)//4)
    code=np.full(256,255,dtype=np.uint8)
    for c,v in zip(b"0129",[0,1,2,3]):code[c]=v
    for ch,indices in by_chr.items():
        assert indices
        pref=out/f"chr{ch}"
        pref.with_suffix(".ind").write_text("".join(" ".join(r)+"\n" for r in selected))
        with pref.with_suffix(".geno").open("xb") as bed:
            header=f"GENO {n:7d} {len(indices):7d} 0 0".encode()
            bed.write(header.ljust(width,b"\0"))
            for offset in range(0,len(indices),4096):
                batch=indices[offset:offset+4096]
                vals=code[geno[np.ix_(batch,ix)]]
                assert np.all(vals<=3)
                packed=np.zeros((len(batch),width),dtype=np.uint8)
                for i in range(4):
                    part=vals[:,i::4];packed[:,:part.shape[1]]|=part<<(6-2*i)
                bed.write(packed.tobytes())
        stats[str(ch)]=dict(markers=len(indices),hashes={ext:sha(pref.with_suffix("."+ext)) for ext in ["geno","snp","ind"]})
    receipt=dict(status="PASS",paper=paper,deposited_individuals=len(people),selected_individuals=n,
                 original_markers=len(geno),reference_positions_retained=sum(map(len,by_chr.values())),
                 original_sha256={p.name:sha(p) for p in (gpath,spath,ipath)},chromosomes=stats)
    with (out/"STUDY-TARGETS.json").open("x") as f:json.dump(receipt,f,indent=2);f.write("\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("stage",type=Path);p.add_argument("paper",choices=["P071","P025"])
    a=p.parse_args();build(a.stage,a.paper)
