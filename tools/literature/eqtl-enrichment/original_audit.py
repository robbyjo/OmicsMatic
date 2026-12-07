"""Independently audit the original distance tables with released intervals, eQTLs and an unmodified background."""
import argparse
from bisect import bisect_left,bisect_right
from collections import Counter,defaultdict
import csv
import gzip
import json
import math
from pathlib import Path
from statistics import fmean,NormalDist
from original_workflow import METHODS,MATCHES,DISTANCES
from original_inputs import CHROMS

def read_rows(p):
    opener=gzip.open if p.suffix==".gz" else open
    with opener(p,"rt") as f:yield from csv.reader(f,delimiter="\t")

def dict_rows(p):
    r=read_rows(p);cols=next(r)
    for row in r:yield dict(zip(cols,row,strict=True))

def variants(ref,inputs,direct):
    genes=defaultdict(list)
    for ch,a,b,g,*_ in read_rows(ref/"CollapsedGeneBounds.hg38.intGENCODEv43.TSS500bp.bed6"):
        genes[g].append((int(a)+int(b))/2)
    intervals=defaultdict(list)
    for ch,a,b,typ,*_ in read_rows(ref/"PartitionCombined.bed"):
        if ch in CHROMS and typ in ("ABC","AllPeaks","Other","OtherIntron"):intervals[ch].append((int(a),int(b)))
    for rows in intervals.values():rows.sort()
    starts={ch:[a for a,b in rows] for ch,rows in intervals.items()}
    for ch,rows in intervals.items():
        if any(a[1]>b[0] for a,b in zip(rows,rows[1:])):raise ValueError("Unexpected overlapping reference partition")
    def intersects(ch,a,b):
        i=bisect_left(starts[ch],b)-1
        return i>=0 and intervals[ch][i][1]>a
    filtered=[]
    for r in dict_rows(inputs/"eqtl.tsv.gz"):
        ch=r["chr"];start=int(r["start"]);end=int(r["end"]);p=float(r["pip"]);g=r["gene_hgnc"]
        if p<.5 or g not in genes or not intersects(ch,start,end):continue
        d=abs(fmean(genes[g])-start)
        limit=next((k for k in (*DISTANCES,30000) if d>0 and d<=1000*k),0)
        filtered.append((ch,start,end,r["varID_hg38"],g,r["tissue"],p,limit))
    original=[(r[0],int(r[1]),int(r[2]),r[3],r[4],r[5],float(r[6]),int(r[7])) for r in read_rows(direct/"variants/GTExVariants.filteredForUniverse.tsv.gz")]
    if Counter(filtered)!=Counter(original):raise ValueError("Independent partition, PIP or mean TSS selection differs from upstream")
    count=0
    for ch,a,b,rs in read_rows(inputs/"background.regional.bed"):
        if intersects(ch,int(a),int(b)):count+=1
    if count!=int((direct/"variants/distalNoncodingBackgroundSNPCount.txt").read_text()):raise ValueError("Background denominator mismatch")
    return set(genes),filtered,count

def intersect(raw,genenames,v):
    positions=defaultdict(list)
    for x in v:positions[x[0]].append(x)
    for rows in positions.values():rows.sort(key=lambda x:x[1])
    starts={ch:[x[1] for x in rows] for ch,rows in positions.items()}
    widths={ch:max(x[2]-x[1] for x in rows) for ch,rows in positions.items()}
    any_overlap=set();hits={m:set() for m in METHODS};linked={m:set() for m in METHODS}
    rows=read_rows(raw);hdr=next(rows);indexes=[hdr.index(k) for k in ("chr","start","end","TargetGene","E2G.Score.qnorm","distance")]
    for r in rows:
        ch,a,b,g,s,dist=(r[i] for i in indexes)
        if ch not in starts or g not in genenames:continue
        start,end=int(a),int(b);xs=starts[ch]
        i=bisect_right(xs,start-widths[ch]);j=bisect_left(xs,end)
        for item in positions[ch][i:j]:
            if item[2]<=start:continue
            any_overlap.add(item)
            for method,include in zip(METHODS,[float(s)>=.177,float(dist)<=54190]):
                if include:
                    hits[method].add(item)
                    if item[4]==g:linked[method].add(item)
    return any_overlap,hits,linked

def main(root,runtime,out):
    inputs=root/"inputs";direct=root/"direct/results";genenames,vs,bg=variants(runtime/"source/resources/genome_annotation",inputs,direct)
    numerical=0;nonfinite=0;max_error=0.;rows=[];gzip_stats=[];tissues=sorted({v[5] for v in vs})
    def check(row,key,exp):
        nonlocal numerical,nonfinite,max_error
        val=row[key]
        if exp is None:
            if val not in ("","NA","NaN"):raise ValueError("Expected missing "+key)
            nonfinite+=1
        else:
            got=float(val);num=float(exp)
            if not math.isclose(num,got,abs_tol=1e-12,rel_tol=1e-12):raise ValueError(f"{key}: independent {num} vs original {got}")
            numerical+=1;max_error=max(max_error,abs(got-num))
    for cell,match,raw in MATCHES:
        available,hits,linked=intersect(inputs/(raw+".tsv.gz"),genenames,vs)
        for method in METHODS:
            dest=direct/method;local=dest/"biosamples"/cell
            bfile=local/"distalNoncodingBackgroundSNPs-enhancerPredictionsInt.tsv.gz"
            bx=read_rows(bfile);first=next(bx);after=set(r[3] for r in bx);previous=len(after|{first[3]})
            qfile=local/"GTExVariants-enhancerPredictionsInt.tsv.gz"
            if qfile.stat().st_size<=100:raise ValueError("Benchmark requires nonempty intersections")
            gzip_stats.append(dict(method=method,biosample=cell,eqtl_overlap_compressed_bytes=qfile.stat().st_size,background_overlap_compressed_bytes=bfile.stat().st_size,
                                   background_distinct_rsid_including_first=previous,background_distinct_rsid_after_header=len(after),first_rsid_recurs_in_other_rows=first[3] in after))
            recall=list(dict_rows(dest/"recallTables/recallTable.byDistance.tsv"))
            for lo,hi in zip([0,*DISTANCES[:-1],0],[*DISTANCES,30000]):
                def stratum(x,t):return x[5]==t and (hi==30000 or x[7]==hi)
                etab=list(dict_rows(dest/"enrichmentTables"/f"enrichmentTable.{lo}to{hi}Kb.tsv"))
                for t in tissues:
                    eligible={x for x in vs if stratum(x,t)}
                    common=lambda data:{x for x in data if stratum(x,t)}
                    n=len({x[:3] for x in eligible})
                    observed=len({x[3] for x in common(available if hi==30000 else hits[method])})
                    nr=len({(*x[:3],x[4]) for x in eligible})
                    ro=len({(*x[:3],x[4]) for x in common(hits[method])});rl=len({(*x[:3],x[4]) for x in common(linked[method])})
                    e=next(r for r in etab if r["GTExTissue"]==t and r["Biosample"]==cell)
                    r=next(r for r in recall if r["GTExTissue"]==t and r["Biosample"]==cell and int(r["distance_max"])==hi)
                    for field,val in [("nVariantsGTExTissue",n),("nVariantsOverlappingEnhancers",observed),("nCommonVariants",bg),("nCommonVariantsOverlappingEnhancers",len(after))]:check(e,field,val)
                    for field,val in [("total.variants",nr if nr else None),("nVariantGenePairsOverlappingEnhancers",ro),("nVariantsOverlappingEnhancersCorrectGene",rl),("recall.total",ro/nr if nr else None),("recall.linking",rl/nr if nr else None),("correctGene.ifOverlap",rl/ro if ro else None)]:check(r,field,val)
                    if n:
                        ratio=observed/n/(len(after)/bg);check(e,"enrichment",ratio)
                        if observed:
                            se=math.sqrt((n-observed)/(observed*n))+(bg-len(after))/(len(after)*bg)
                            check(e,"SE_log_enr",se)
                            for field,sign in [("CI_enr_low",-1),("CI_enr_high",1)]:
                                check(e,field,ratio*math.exp(sign*NormalDist().inv_cdf(.975)*se))
                    if hi==30000 and t==match:rows.append(dict(cell=cell,method=method,tissue=t,eligible_coordinates=n,overlap_coordinates=observed,eligible_pairs=nr,
                                                               thresholded_overlap_pairs=ro,thresholded_linked_pairs=rl,common_overlaps=len(after),enrichment=float(e["enrichment"])))
    obj=dict(status="PASS",tissues=tissues,filtered_eqtl_gene_tissue_rows=len(vs),distal_background=bg,numeric_checks=numerical,nonfinite_checks=nonfinite,max_absolute_error=max_error,
             source_sentinel_bytes=100,positive_intersection_cases=gzip_stats,matched_all_distance_examples=rows,
             inputs=json.loads((root/"input-provenance.json").read_text()),background=json.loads((root/"background-all.json").read_text()))
    out.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True);p.add_argument("--runtime",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();main(a.root,a.runtime,a.out)
