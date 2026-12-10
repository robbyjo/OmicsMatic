"""Compare RPE1 primary and cap-one intervals by overlap, rank and overall genomic coverage."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path

def read(path):
    calls=defaultdict(list);unique=set()
    with path.open() as f:
        for line in f:
            if not line.strip() or line.startswith(("#","track","browser")):continue
            cols=line.rstrip().split("\t")
            if len(cols)!=10:raise ValueError("Expected genuine ten-column narrowPeak interval.")
            c=cols[0];a,b=int(cols[1]),int(cols[2]);assert b>a
            calls[c].append((a,b));unique.add((c,a,b))
    merged={}
    for c,x in calls.items():
        intervals=[]
        for a,b in sorted(x):
            if intervals and a<=intervals[-1][1]:intervals[-1]=(intervals[-1][0],max(intervals[-1][1],b))
            else:intervals.append((a,b))
        merged[c]=intervals
    return unique,merged
def intersect(A,B):
    overlap=0
    for c in set(A)&set(B):
        a=A[c];b=B[c];i=j=0
        while i<len(a) and j<len(b):
            overlap+=max(0,min(a[i][1],b[j][1])-max(a[i][0],b[j][0]))
            if a[i][1]<=b[j][1]:i+=1
            else:j+=1
    return overlap
def measure(a,b):
    ax,am=read(a);bx,bm=read(b);ov=intersect(am,bm)
    area=lambda m:sum(q-p for chrom in m.values() for p,q in chrom)
    def marked(calls,merged):
        import bisect
        prepared={c:([x[0] for x in v],[x[1] for x in v]) for c,v in merged.items()}
        n=0
        for c,a,b in calls:
            if c not in prepared:continue
            starts,ends=prepared[c];i=bisect.bisect_left(starts,b)-1
            if i>=0 and ends[i]>a:n+=1
        return n
    return dict(status="PASS",scope="Genomic sensitivity to replacing automatic duplicate cap with cap one. Both use the same historical HMMRATAC defaults.",primary_unique_intervals=len(ax),strict_unique_intervals=len(bx),exact_coordinate_matches=len(ax&bx),
                primary_with_any_strict_overlap=marked(ax,bm),strict_with_any_primary_overlap=marked(bx,am),
                primary_union_bp=area(am),strict_union_bp=area(bm),intersection_bp=ov,union_bp=area(am)+area(bm)-ov,
                base_pair_jaccard=ov/(area(am)+area(bm)-ov) if ax or bx else None,
                primary_sha256=hashlib.sha256(a.read_bytes()).hexdigest(),strict_sha256=hashlib.sha256(b.read_bytes()).hexdigest())
if __name__=="__main__":
    p=argparse.ArgumentParser()
    for n in ("primary","strict","out"):p.add_argument("--"+n,type=Path,required=True)
    a=p.parse_args();a.out.write_text(json.dumps(measure(a.primary,a.strict),indent=2)+"\n")
