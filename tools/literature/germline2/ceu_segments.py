"""Check GERMLINE2 intervals by exhaustive pairwise allele-string comparison."""
import argparse
import json
import math
from pathlib import Path
from ceu_panel import checksum, interpolate


def panel_inputs(panel):
    ids=[r.split()[1] for r in (panel/"study.sample").read_text().splitlines()[2:]]
    matrix=[bytearray() for _ in range(2*len(ids))]
    positions=[]
    with (panel/"study.haps").open() as src:
        for line in src:
            row=line.split()
            positions.append(int(row[2]))
            if len(row)!=5+len(matrix):
                raise ValueError("Wrong haplotype count")
            for hap,value in zip(matrix,row[5:]):
                hap.append(int(value))
    n=len(positions)//64
    words=[[bytes(hap[i*64:(i+1)*64]) for i in range(n)] for hap in matrix]
    bp,cm=[],[]
    for row in (panel.parent/"chr22.map").read_text().splitlines():
        p,_,c=row.split()
        bp.append(int(p))
        cm.append(float(c))
    return ids,words,positions,[interpolate(pos,bp,cm) for pos in positions]


def matching_runs(hits,gaps):
    if not hits:
        return
    first=last=hits[0]
    matched=1
    for word in hits[1:]:
        if word-last>gaps+1:
            yield first,last,matched
            first=word
            matched=0
        matched+=1
        last=word
    yield first,last,matched


def expected(panel,haploid,gaps,min_cm):
    ids,words,pos,cm=panel_inputs(panel)
    n=len(words[0])
    total=2*len(ids) if haploid else len(ids)
    segments={}
    for i in range(total):
        for j in range(i+1 if haploid else i,total):
            if haploid:
                hits=[k for k,(a,b) in enumerate(zip(words[i],words[j])) if a==b]
                names=(ids[i//2]+"."+str(i%2),ids[j//2]+"."+str(j%2))
            else:
                a,b=words[2*i:2*i+2]
                c,d=words[2*j:2*j+2]
                if i==j:
                    hits=[k for k in range(n) if a[k]==b[k]]
                else:
                    hits=[k for k in range(n) if a[k]==c[k] or a[k]==d[k] or b[k]==c[k] or b[k]==d[k]]
                names=(ids[i],ids[j])
            for first,last,matched in matching_runs(hits,gaps):
                start,end=64*first,64*(last+1)-1
                length=cm[end]-cm[start]
                if length<min_cm:
                    continue
                span=last-first+1
                # At chromosome end the release subtracts even a gap allowance
                # for which there were no further markers to accrue gaps.
                tail=min(gaps,n-last-1)
                gap_field=(span-matched+tail-gaps)%2**32
                key=(*sorted(names),pos[start],pos[end],span,gap_field)
                if key in segments:
                    raise ValueError("Duplicate expected interval: "+str(key))
                segments[key]=length
    return segments,pos,cm


def covered_length(intervals):
    merged=[]
    for a,b in sorted(intervals):
        if not merged or a>merged[-1][1]:
            merged.append([a,b])
        else:
            merged[-1][1]=max(merged[-1][1],b)
    return sum(b-a for a,b in merged)


def copy_coverage(segments,positions,cm,truth,haploid):
    lo,hi=truth["start_cm"],truth["end_cm"]
    bypos=dict(zip(positions,cm))
    rows=[]
    for (left,right,start,end,_,_),length in segments.items():
        focal=({left,right}=={"donor","target"}) if not haploid else (
            "donor.0" in (left,right) and (left.startswith("target.") or right.startswith("target.")))
        if focal:
            rows.append((bypos[start],bypos[end],length))
    metrics={}
    for threshold in (1,4,8,12):
        full=[(a,b) for a,b,length in rows if length>=threshold]
        pieces=[(max(a,lo),min(b,hi)) for a,b in full if min(b,hi)>max(a,lo)]
        covered=covered_length(pieces)
        metrics[str(threshold)]=dict(calls_for_focal_pair=len(full),calls_overlapping_tract=len(pieces),
                                     tract_union_cm=covered,fraction_of_known_tract=covered/(hi-lo),
                                     max_single_call_fraction=max((b-a for a,b in pieces),default=0.)/(hi-lo))
    return metrics


def check(panel,match,haploid,gaps,min_cm):
    exp,positions,cm=expected(panel,haploid,gaps,min_cm)
    observed={}
    with match.open() as stream:
        for line in stream:
            fields=line.split()
            if not fields:
                continue
            if len(fields)!=7:
                raise ValueError("Expected seven original text columns: "+line)
            a,b,start,end,distance,words,omitted=fields
            key=(*sorted((a,b)),int(start),int(end),int(words),int(omitted))
            if key in observed:
                raise ValueError("Duplicate reported interval "+str(key))
            observed[key]=float(distance)
    if observed.keys()!=exp.keys():
        raise ValueError("Different interval identities, endpoints, word counts or gap fields: "
                         +str((len(exp),len(observed),list(exp.keys()-observed.keys())[:2],
                               list(observed.keys()-exp.keys())[:2])))
    worst=0.
    for key,d in observed.items():
        accurate=exp[key]
        # Upstream prints six significant digits. Allow half a unit in the
        # last printed decimal and a small margin for binary rounding.
        limit=0.500001*10**(math.floor(math.log10(accurate))-5) if accurate else 1e-14
        if not math.isfinite(d) or abs(d-accurate)>limit+1e-13:
            raise ValueError("Unexpected genetic distance: "+str((key,d,accurate)))
        worst=max(worst,abs(d-accurate))
    settings=json.loads((panel.parent/"inputs.json").read_text())
    result=dict(segments=len(exp),distinct_output_id_pairs=len({k[:2] for k in exp}),
                self_id_segments=sum(k[0]==k[1] for k in exp),
                unsigned_gap_wrap_segments=sum(k[-1]>=2**31 for k in exp),
                at_least_cm={str(t):sum(d>=t for d in exp.values()) for t in (1,4,8,12)},
                maximum_printed_cm_error=worst,output_sha256=checksum(match))
    if panel.name!="observed":
        result["known_tract_coverage"]=copy_coverage(exp,positions,cm,settings["known_copied_tract"],haploid)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("panel","match","out"):
        p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--haploid",action="store_true")
    p.add_argument("--gaps",type=int,default=1)
    p.add_argument("--min-cm",type=float,default=1.)
    args=p.parse_args()
    report=check(args.panel,args.match,args.haploid,args.gaps,args.min_cm)
    with args.out.open("x") as out:
        json.dump(report,out,indent=2)
        out.write("\n")
