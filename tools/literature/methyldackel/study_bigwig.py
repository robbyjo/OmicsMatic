"""Independently check WGBS beta counts against coordinate-indexed bigWig values in the first S8 interval per chromosome."""
import argparse,bisect,collections,csv,json,math,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

def run(root):
    import pybigtools
    atlas=json.loads((root/"STUDY-ATLAS-PROFILES.json").read_bytes());samples={}
    by_chrom={}
    for r in csv.DictReader((root/"refs/S8.tsv").open(),delimiter="\t"):by_chrom.setdefault(r["chromosome"],(int(r["start"]),int(r["stop"])))
    assert len(by_chrom)==23
    for record in atlas["datasets"]:
        sample=record["sample"];url=record["url"].replace(".beta",".bigwig")
        tables=collections.defaultdict(list)
        for row in csv.DictReader((root/sample/"source-cpg-counts.tsv").open(),delimiter="\t"):
            c,p=row["chrom"],int(row["start"]);left,right=by_chrom[c];m,u=int(row["methylated"]),int(row["unmethylated"])
            if left<=p<right and 0<m+u<255:tables[c].append((p,m/(m+u)))
        def check(c):
            h=pybigtools.open(url);l,r=by_chrom[c];segs=list(h.records(c,l,r));starts=[v[0] for v in segs];h.close()
            errs=[];missing=0
            for p,fraction in tables[c]:
                i=bisect.bisect_right(starts,p)-1
                if i<0 or segs[i][1]<=p:missing+=1;continue
                errs.append(abs(fraction-segs[i][2]))
            return errs,missing
        with ThreadPoolExecutor(4) as ex:x=list(ex.map(check,by_chrom))
        errs=[z for err,_ in x for z in err];missing=sum(m for _,m in x)
        samples[sample]=dict(source=url,regions_compared=len(x),covered_count_pairs=sum(map(len,tables.values())),paired_bigWig_positions=len(errs),missing_bigWig_positions=missing,
                 within_0_000501=sum(e<=0.000501 for e in errs),max_absolute_fraction_error=max(errs))
        assert sum(e>0.000501 for e in errs)==0 and missing==0 and len(errs)>300
    (root/"STUDY-BIGWIG.json").write_text(json.dumps(dict(status="PASS",samples=samples,comparison="First published S8 interval per chromosome; forward C position against the independent source-coordinate bigWig. The bigWig stores rounded methylation and the source beta supplies both counts."),indent=2)+"\n")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("--module-path",type=Path);a=p.parse_args()
    if a.module_path:sys.path.insert(0,str(a.module_path.resolve()))
    run(a.root)
