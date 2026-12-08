"""Map the 598 published P174 intervals to the atlas' absolute hg38 CpG numbers without using participant reads."""
import argparse,bisect,collections,csv,gzip,hashlib,json,re,time,urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

BLOCKS="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE186nnn/GSE186458/suppl/GSE186458_blocks.s207.hg38.bed.gz"
FASTA="https://storage.googleapis.com/gcp-public-data--broad-references/hg38/v0/Homo_sapiens_assembly38.fasta"
GENERATION="1575676516681666"
def out(path,header,rows):
    with path.open("w",newline="") as h:
        t=csv.writer(h,delimiter="\t",lineterminator="\n");t.writerow(header);t.writerows(rows)
def req(url,start,end):
    for attempt in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url,headers={"Range":f"bytes={start}-{end-1}","User-Agent":"OmicsMatic public methylation interval study"}),timeout=65) as res:
                chunk=res.read();span=res.headers.get("Content-Range","")
                assert res.status==206 and span.startswith(f"bytes {start}-{end-1}/") and len(chunk)==end-start
                return chunk
        except (OSError,TimeoutError):
            if attempt==3:raise
            time.sleep(1+attempt)
def run(root):
    ref=root/"refs";t=list(csv.DictReader((ref/"S8.tsv").open(),delimiter="\t"));reg=[(r["chromosome"],int(r["start"]),int(r["stop"])) for r in t]
    windows=json.loads(gzip.decompress((ref/"S8-windows.json.gz").read_bytes()));assert len(reg)==len(set(reg))==len(windows)==598
    splits=collections.defaultdict(list)
    for i,(c,s,e) in enumerate(reg):splits[c].append((s-2,e+2,i))
    splits={c:sorted(v) for c,v in splits.items()};ends={c:[v[1] for v in vs] for c,vs in splits.items()}
    assert all(xs==sorted(xs) for xs in ends.values())
    selected=collections.defaultdict(list);block_count=0;last=0
    with gzip.open(ref/"atlas-blocks.hg38.bed.gz","rt") as f:
        for line in f:
            c,a,b,first,stop=line.rstrip().split("\t")[:5];a,b,first,stop=map(int,(a,b,first,stop));block_count+=1
            assert last+1==first and first<stop and a<b;last=stop-1
            # The atlas counts its C positions from one and gives an exclusive end.
            a-=1;b-=1
            if c not in splits:continue
            i=bisect.bisect_right(ends[c],a)
            for left,right,k in splits[c][i:i+2]:
                if left>=b:break
                if right>a: selected[k].append((a,b,first,stop))
    assert len(selected)==598
    fai=urllib.request.urlopen(FASTA+".fai?generation=1575676516578189",timeout=60).read()
    assert hashlib.sha256(fai).hexdigest()=="edefd93c489dc1baefad312f40388089f8db5cf6dcc3ba0955669ead274e8b6b"
    fmt={k:[int(i) for i in v] for k,*v in (line.split("\t") for line in fai.decode().splitlines())}
    def coordinate(i):
        c,s,e=reg[i];lo=s-2;hi=e+2;sequence=windows[f"{c}:{lo}-{hi}"].upper()
        anchors={p:n for a,b,f,k in selected[i] for p,n in [(a,f),(b-1,k-1)]}
        sites=[lo+m.start() for m in re.finditer("CG",sequence)]
        inner=[a for a in anchors if a in sites]
        observed=[p for p in anchors if lo<=p<hi-1]
        assert all(p in sites for p in observed)
        actual_matches=len(observed);unshifted_matches=sum(p+1 in sites for p in observed if p+1<hi-1)
        used=0
        if not inner:
            closest=min(anchors,key=lambda p:min(abs(p-lo),abs(p-hi)))
            left=min(closest,lo);right=max(closest+2,hi);_,offset,bases,linew=fmt[c]
            def byte(n):return offset+(n//bases)*linew+n%bases
            p,q=byte(left),byte(right-1)+1;raw=req(FASTA+"?generation="+GENERATION,p,q);used=len(raw)
            extended=re.sub(b"\\s",b"",raw).decode().upper()
            assert len(extended)==right-left and extended[lo-left:hi-left]==sequence
            sites=[left+m.start() for m in re.finditer("CG",extended)]
            assert closest in sites
            inner=[closest]
        delta=anchors[inner[0]]-sites.index(inner[0])
        assert all(anchors[a]-sites.index(a)==delta for a in anchors if a in sites)
        results=[(c,p,delta+j) for j,p in enumerate(sites) if s-1<=p<e]
        assert results
        return results,used,actual_matches,unshifted_matches
    with ThreadPoolExecutor(8) as pool:groups=list(pool.map(coordinate,range(len(reg))))
    got={}
    for vals,*_ in groups:
        for c,p,i in vals:
            if (c,p) in got:assert got[c,p]==i
            got[c,p]=i
    assert len(set(got.values()))==len(got)
    out(ref/"regional-cpg-index.tsv",["chrom","start","cpg_index_1based"],[(c,p,i) for (c,p),i in sorted(got.items(),key=lambda x:x[1])])
    for name,offset in [("literal",0),("one-based-inclusive",-1)]:
        with (ref/(name+".bed")).open("w") as h:
            for i,(c,s,e) in enumerate(reg,1):h.write(f"{c}\t{s+offset}\t{e}\tS8_{i:03d}\n")
    (root/"STUDY-INDEX.json").write_text(json.dumps(dict(status="PASS",regions=len(reg),atlas_segments=block_count,genomic_CpGs_indexed=last,
        regional_unique_CpG_sites=len(got),regions_mapped_from_deposited_local_sequence=sum(not v[1] for v in groups),supplemental_sequence_range_requests=sum(bool(v[1]) for v in groups),
        supplemental_range_payload_bytes=sum(v[1] for v in groups),atlas_one_based_anchors_matching_GRCh38=sum(v[2] for v in groups),same_interior_anchors_matching_if_used_as_zero_based=sum(v[3] for v in groups),source=BLOCKS,reference_generation=GENERATION,
        coordinate_unit="Forward-strand C, zero-based genomic position, one-based CpG index. Primary intervals are literal [start,stop); sensitivity converts one-based inclusive to [start-1,stop)."),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);a=p.parse_args();run(a.root)
