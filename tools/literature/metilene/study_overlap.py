"""Compare coordinate-matched healthy cell-type and published clinical effects without pooling cohorts."""
import argparse,bisect,collections,csv,json,math,statistics
from pathlib import Path

def run(root):
    with (root/"refs/S8-region-statistics.tsv").open() as f:s8=list(csv.DictReader(f,delimiter="\t"))
    coordinates={(r["chromosome"],int(r["start"]),int(r["stop"])):float(r["difference_percentage_points"])/100 for r in s8}
    rows={}
    for coords,shift in [("as-bed",0),("one-based-inclusive",-1)]:
        src=root/"direct"/("S8-depth5-S8-"+coords+".tsv")
        clinical=[];atlas=[];sig=[];directions=collections.Counter()
        for line in src.read_text().splitlines():
            c,s,e,q,d,n,*_=line.split();s,e,q,d,n=int(s),int(e),float(q),float(d),int(n)
            matches=[(a,b,x) for (ch,a,b),x in coordinates.items() if ch==c and a+shift<=s and e<=b]
            assert len(matches)==1,(line,matches)
            effect=matches[0][2];clinical.append(effect);atlas.append(d)
            strict=q<.01 and abs(d)>.1 and n>=10 and e>s
            if strict:
                sig.append((effect,d));directions["same" if effect*d>0 else "opposite"]+=1
        rows[coords]=dict(emitted=len(clinical),signed_pearson_among_emitted=statistics.correlation(clinical,atlas),
            signed_pearson_among_strict=statistics.correlation(*zip(*sig)),
            strict=len(sig),strict_direction_same=directions["same"],strict_direction_opposite=directions["opposite"])
    published=[(s,e) for c,s,e in coordinates if c=="chr21"]
    for d in (5,31):
        detected=[];strict=[];overlaps=set()
        for line in (root/"direct"/f"chr21-depth{d}.tsv").read_text().splitlines():
            c,s,e,q,eff,n,*_=line.split();s,e,q,eff,n=int(s),int(e),float(q),float(eff),int(n)
            hit={i for i,(a,b) in enumerate(published) if s<b and a<e}
            if hit:detected.append((s,e))
            if q<.01 and abs(eff)>.1 and n>=10 and e>s and hit:strict.append((s,e));overlaps.update(hit)
        rows["chromosome_depth"+str(d)]=dict(chromosome_published_regions=len(published),
            discovered_regions_overlapping_any_published_region=len(detected),strict_regions_overlapping_any_published_region=len(strict),
            published_regions_overlapping_any_strict_region=len(overlaps))
    return dict(status="PASS",profiles=rows,scope="External B-cell minus monocyte effects and published KDM2A case minus control effects describe separate contrasts. Correlations are descriptive and conditional on both studies' selections. Chromosome overlaps use nonempty half-open interval intersection.")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);a=p.parse_args();(a.root/"STUDY-OVERLAP.json").write_text(json.dumps(run(a.root),indent=2)+"\n")
