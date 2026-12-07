"""Connect measured LDLR, archived nulls and the released genotype orientation controls."""
import argparse
import json
from pathlib import Path

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for k in ("ldlr","original","out"):parser.add_argument("--"+k,type=Path,required=True)
    args=parser.parse_args()
    cases=[]
    for trait,panel in [("quantitative","expression"),("binary","binary")]:
        inputs=args.ldlr/"inputs"/panel
        for cutoff in (3,10):
            for ridge in (False,True):
                name=f"{panel}-{cutoff}-"+("ridge" if ridge else "default")
                sub=inputs/f"mac{cutoff}"
                cases.append(dict(name=name,gene="LDLR",chrom="19",trait=trait,ridge=ridge,
                                  genotypes=sub/"genotypes.tsv",variants=sub/"variants.tsv",
                                  null=inputs/"null.tsv",bim=inputs/"locus.bim",source_prefix=args.ldlr/"direct"/name/"result"))
        original_bim=args.original/"source/SAIGE-main/extdata/input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly.bim"
        for name,group,gene,chrom,bim in [
                ("source-"+trait,trait,"GENE1","1",original_bim),
                ("joint-"+trait,"three-"+trait,"THREE","1",args.original/"fixtures/orientation.bim"),
                ("reversed-"+trait,"threeflip-"+trait,"THREE","1",args.original/"fixtures/orientation-flip.bim"),
                ("mixed-null-"+panel,"human-"+panel,"LDLR","19",inputs/"locus.bim")]:
            sub=args.original/"exports"/group
            prefix=args.original/"direct"/("smoke-"+trait)/"result" if group==trait else sub/"result"
            cases.append(dict(name=name,gene=gene,chrom=chrom,trait=trait,ridge=False,genotypes=sub/"genotypes.tsv",
                              variants=sub/"variants.tsv",null=sub/"null.tsv",bim=bim,source_prefix=prefix,
                              unrounded=sub/"unrounded.tsv"))
    for c in cases:
        for key in ("genotypes","variants","null","bim"):
            if not c[key].is_file():raise FileNotFoundError(c[key])
    args.out.write_text(json.dumps(cases,default=str,indent=2)+"\n")

if __name__=="__main__":main()
