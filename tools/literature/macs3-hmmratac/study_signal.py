"""Compare hg19 accessible-region summits to the source lab's same-sample hg38 coverage track."""
import argparse
from bisect import bisect_left,bisect_right
from collections import defaultdict,Counter
import hashlib,json
from pathlib import Path
from statistics import median
import math

CHROMS=[f'chr{i}' for i in range(1,23)]+['chrX','chrY']
OFFSETS=(-2000,2000)
HALF_WIDTH=50
MAX_PER_CHROMOSOME=500

def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def mapped_window(converter,chrom,left,right):
    """Require exactly one chain and contiguous target coordinates for every source base."""
    chain=None;first=None;last=None
    for p in range(left,right):
        hits=converter.chain_file.query(chrom,p)
        if hits is None or len(hits)!=1:return None
        source_start,_,(target_start,current)=hits[0]
        if current.target_name!=chrom:return None
        coord=target_start+p-source_start
        if current.target_strand=='-':coord=current.target_size-1-coord
        if chain is None:
            chain=current;first=coord
        elif current is not chain or coord!=first+(p-left)*(1 if chain.target_strand=='+' else -1):
            return None
        last=coord
    return min(first,last),max(first,last)+1

def audit(peaks,bw,chain):
    import numpy as np
    import pyBigWig
    from pyliftover import LiftOver
    if chain.name.endswith('.gz'):
        converter=LiftOver(str(chain))
    else:raise ValueError('Provide a complete hg19-to-hg38 UCSC chain.gz')
    signal=pyBigWig.open(str(bw));chrom_sizes=signal.chroms()
    calls=defaultdict(list)
    with peaks.open() as f:
        for line in f:
            if line.startswith(('#','track','browser')) or not line.strip():continue
            c=line.rstrip().split('\t'); assert len(c)>=10
            start,end,rel=int(c[1]),int(c[2]),int(c[9])
            if c[0] in CHROMS:
                assert 0<=rel<end-start
                calls[c[0]].append((start,end,start+rel))
    counts=Counter();all_rows=[];by_chrom={}
    for chrom in CHROMS:
        arr=sorted(calls[chrom]);starts=[x[0] for x in arr];endmax=[];run=0
        for x in arr: run=max(run,x[1]);endmax.append(run)
        m=len(arr)
        if not m:continue
        count=min(MAX_PER_CHROMOSOME,m)
        indices=[int((i+0.5)*m/count) for i in range(count)]
        selected=[]
        def overlap(a,b):
            i=bisect_left(starts,b)-1
            return i>=0 and endmax[i]>a
        def query(center):
            left=center-HALF_WIDTH;right=center+HALF_WIDTH
            if left<0:return None
            mapped=mapped_window(converter,chrom,left,right)
            if mapped is None or chrom not in chrom_sizes:return None
            start,last=mapped
            if start<0 or last>chrom_sizes[chrom]:return None
            values=np.asarray(signal.values(chrom,start,last,numpy=True),dtype=float)
            return float(np.nansum(values)/len(values)),int(np.isfinite(values).sum())
        for i in indices:
            c=arr[i][2];counts['sampled_summits']+=1
            if any(overlap(c+x-HALF_WIDTH,c+x+HALF_WIDTH) for x in OFFSETS):
                counts['excluded_flank_overlaps_called_region']+=1;continue
            v=[query(c+offset) for offset in (0,*OFFSETS)]
            if any(t is None for t in v):counts['excluded_nonunique_or_discontinuous_mapping']+=1;continue
            if not any(t[1] for t in v):counts['excluded_all_three_windows_missing']+=1;continue
            selected.append((v[0],v[1],v[2]))
        all_rows.extend(selected);by_chrom[chrom]=dict(called_peaks=m,sampled=len(indices),comparable=len(selected))
    def stats(rows):
        if not rows:return {}
        s=np.array([r[0][0] for r in rows]);fl=np.array([(r[1][0]+r[2][0])/2 for r in rows])
        return dict(pairs=int(len(rows)),summit_mean=float(s.mean()),flank_mean=float(fl.mean()),ratio_of_means=float(s.mean()/fl.mean()) if fl.mean() else None,
                    summit_median=float(np.median(s)),flank_median=float(np.median(fl)),median_within_pair_difference=float(np.median(s-fl)),
                    mean_within_pair_difference=float((s-fl).mean()),summit_exceeds_flanks=int(np.sum(s>fl)),equal_signal=int(np.sum(s==fl)),
                    summit_below_flanks=int(np.sum(s<fl)),summit_covered_bases=sum(x[0][1] for x in rows),flank_covered_bases=sum(x[1][1]+x[2][1] for x in rows))
    full=stats(all_rows);always=stats([r for r in all_rows if all(t[1]==2*HALF_WIDTH for t in r)])
    assert full.get('pairs',0)>0
    signal.close()
    return dict(status='PASS',scope='Same WT/mock RPE1 library. Independent GEO GRCh38 deepTools signal produced after Picard duplicate removal, queried around HMMRATAC hg19 summits reconstructed from the original reads.',peak_sha256=sha(peaks),geo_bigwig_sha256=sha(bw),chain_sha256=sha(chain),
                design=dict(summit_window_bp=2*HALF_WIDTH,control_centers_bp_from_summit=OFFSETS,maximum_evenly_spaced_coordinates_per_canonical_chromosome=MAX_PER_CHROMOSOME,
                            selection='Chromosome-balanced rank centers without peak-score selection; matched flanks must avoid all called peaks and map as exact-length, same-chromosome windows on one unique chain.',
                            signal='Treat absent BigWig bases as zero; omit triple-empty sets. Also report the complete-coverage sensitivity.'),
                counts=dict(counts),chromosomes=by_chrom,all_comparable=full,all_bases_covered_sensitivity=always)
if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ['peaks','bw','chain','out']:p.add_argument('--'+n,type=Path,required=True)
    a=p.parse_args();a.out.write_text(json.dumps(audit(a.peaks,a.bw,a.chain),indent=2)+'\n')
