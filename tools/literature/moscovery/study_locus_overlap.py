"""Check the published lead-marker overlaps by disclosed chromosome and distance criteria."""
import argparse
import itertools
import json
from pathlib import Path
from study_tables import METHODS,workbook


def main(stage,out):
    results={}
    reported={"binary":[31,23,22,22],"quantitative":[34,36,32,31]}
    for tag,files in [("binary",(7,8,9)),("quantitative",(10,11,12))]:
        loci=[]
        for k in files:
            rows=list(workbook(stage/f"mmc{k}.xlsx"))
            variants=[dict(zip(rows[1],r)) for r in rows[2:]]
            loci.append([(v['Chr'],int(v['bp']),v['SNP']) for v in variants if v['Chr']!='25'])
        effects=[]
        for radius in [250_000,500_000,1_000_000]:
            def nearby(a,b):
                return a[0]==b[0] and abs(a[1]-b[1])<=radius
            matches=[]
            for i,j in [(0,1),(0,2),(1,2)]:
                pairs=[(a,b) for a,b in itertools.product(loci[i],loci[j]) if nearby(a,b)]
                assert len(pairs)==len({a for a,b in pairs})==len({b for a,b in pairs})
                matches.append(len(pairs))
            triples=[(a,b,c) for a,b,c in itertools.product(*loci) if nearby(a,b) and nearby(a,c) and nearby(b,c)]
            matches.append(len(triples))
            effects.append(dict(radius_bp=radius,observed=matches,all_counts_match_report=matches==reported[tag]))
        results[tag]=dict(published=reported[tag],windows=effects)
        assert effects[-1]['all_counts_match_report']
    with out.open("x") as f:
        json.dump(dict(status="PASS",method_pairs=["MosCoverY/PAR-LOY","MosCoverY/mLRRY","PAR-LOY/mLRRY","all three"],
            results=results,criterion="Same source chromosome. Lead coordinates within the stated physical distance, inclusively, for every pair. The numeric Chr=25 SNP shared by all three quantitative workbooks is excluded to match manuscript denominators.",
            inference="1 Mb reproduces all eight published overlaps. Alternative windows show that aggregate agreement does not identify the exact authors' cross-method clumping rule or validate historical LD estimates."),f,indent=2);f.write("\n")
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--stage",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();main(a.stage,a.out)
