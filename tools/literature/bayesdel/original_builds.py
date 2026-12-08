"""Compare both original noAF assemblies through an independently published UCSC chain at the validated chr13 locus."""
import bisect,gzip,hashlib,json
from pathlib import Path
import sys,urllib.request,subprocess

root=Path(sys.argv[1]).resolve()
url="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"
chain=root/"refs/hg19ToHg38.over.chain.gz"
if not chain.exists():chain.write_bytes(urllib.request.urlopen(url,timeout=60).read())
def score(path):
    with gzip.open(path,"rt") as f:
        next(f)
        return {(int(pos),ref,alt):v for line in f for c,pos,ref,alt,v in [line.rstrip("\n").split("\t")]}
old=score(root/"data/GRCh37-noAF.tsv.gz");new=score(root/"data/GRCh38-noAF.tsv.gz")
positions=sorted({pos-1 for pos,_,_ in old})
mappings={p:[] for p in positions};complement=str.maketrans("ACGT","TGCA")
with gzip.open(chain,"rt") as f:
    active=False
    for line in f:
        cols=line.split()
        if not cols:active=False;continue
        if cols[0]=="chain":
            _,_,tc,_,ts,tstart,tend,qc,ql,qs,qstart,qend,cid=cols
            active=tc=="chr13" and int(tstart)<=positions[-1] and int(tend)>positions[0]
            t,q=int(tstart),int(qstart); ql=int(ql)
            if active:assert ts=="+"
        elif active:
            size=int(cols[0])
            begin=bisect.bisect_left(positions,t);end=bisect.bisect_left(positions,t+size)
            for p in positions[begin:end]:
                pos=q+p-t
                mappings[p].append((qc,(pos if qs=="+" else ql-1-pos)+1,qs,cid))
            t+=size+(int(cols[1]) if len(cols)>1 else 0)
            q+=size+(int(cols[2]) if len(cols)>1 else 0)
differences=[];ids=set();offsets=set()
for (pos,ref,alt),truth in old.items():
    mapping,=mappings[pos-1];chr38,p38,strand,cid=mapping
    assert chr38=="chr13"
    if strand=="-":ref=ref.translate(complement);alt=alt.translate(complement)
    differences.append(abs(float(new[p38,ref,alt])-float(truth)))
    ids.add(cid);offsets.add(p38-pos)
assert max(differences)==0 and len(differences)==len(new)
report=dict(status="PASS",source=url,bytes=chain.stat().st_size,sha256=hashlib.sha256(chain.read_bytes()).hexdigest(),
            directional_mapping="hg19 target blocks to hg38 query coordinates",chain_ids=sorted(ids),
            validated_alleles=len(differences),distinct_positions=len(positions),maximum_abs_noAF_difference=max(differences),
            observed_position_shifts_within_region_only=sorted(offsets))
uri="gs://fhs-data/joehanes/omicsmatic/references/rtracklayer/5c0598e500ceb5a7/hg19ToHg38.over.chain.gz"
generation="1796332739452745"
with subprocess.Popen(["gcloud","storage","cat",uri+"#"+generation],stdout=subprocess.PIPE) as proc:
    assert hashlib.file_digest(proc.stdout,"sha256").hexdigest()==report["sha256"] and proc.wait()==0
report.update(reused_gcs_generation=generation,reference_uri=uri,full_generation_readback=True,restore=["gcloud","storage","cp",uri+"#"+generation,chain.name])
(root/"ORIGINAL-ASSEMBLIES.json").write_text(json.dumps(report,indent=2)+"\n")
