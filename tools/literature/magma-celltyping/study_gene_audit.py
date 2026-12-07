"""Check rsID coordinates against the GRCh37 European LD panel and summarize each genuine gene analysis."""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path

from study_genes import FACTORS


def main():
    arg=argparse.ArgumentParser(description=__doc__)
    for k in ("refs","genes","out"):arg.add_argument("--"+k,type=Path,required=True)
    a=arg.parse_args();factors={};coord={};shared=None
    for factor,(stem,n) in FACTORS.items():
        digest=hashlib.sha256();total=0;repeated=0
        with gzip.open(a.refs/(stem+".tsv.gz"),"rb") as src:
            next(src)
            for row in src:
                key,chrom,bp,_=row.split(b"\t",3)
                digest.update(b"\t".join((key,chrom,bp))+b"\n");total+=1
                if shared is None:
                    repeated+=key in coord
                    coord[key]=int(chrom)*10**9+int(bp)
        key_digest=digest.hexdigest()
        if shared is None:
            shared=key_digest;dups=repeated
        if key_digest!=shared:raise ValueError("Distinct GWAS coordinate sequences; compare each release separately")
        f=a.genes/factor/"factor.genes.out"
        with f.open() as fit:
            names=next(fit).split();pool=[dict(zip(names,r.split())) for r in fit if r.strip()]
        if any(int(x["N"])!=n for x in pool) or len({x["GENE"] for x in pool})!=len(pool):raise ValueError("Unexpected gene IDs or N")
        best=min(pool,key=lambda z:float(z["P"]))
        factors[factor]=dict(source_input_rows=total,source_sample_size=n,genes=len(pool),
                             nonsignificant_or_null_count_at_bonferroni=sum(float(z["P"])>=.05/len(pool) for z in pool),
                             significant_at_bonferroni=sum(float(z["P"])<.05/len(pool) for z in pool),lowest_gene_p=best)
    coord_counts=Counter()
    with (a.genes/"ld/g1000_eur.bim").open("rb") as bim:
        for r in bim:
            chrom,key,cm,bp,al1,al2=r.split()
            if key not in coord:continue
            coord_counts["matched_id_rows"]+=1
            if coord[key]==int(chrom)*10**9+int(bp):coord_counts["same_coordinate"]+=1
            else:coord_counts["different_coordinate"]+=1
    if coord_counts["same_coordinate"]<.99*len(coord):raise ValueError("Reference build check failed")
    a.out.write_text(json.dumps(dict(all_six_snp_chr_bp_rows_identical=True,shared_snp_chr_bp_sha256=shared,
        duplicate_gwas_marker_ids=dups,expected_unique_rsids=len(coord),reference_coordinate_audit=dict(coord_counts),factors=factors),indent=2)+"\n")
if __name__=="__main__":main()
