"""Prepare unambiguous per-SNP Z scores in the original public studies' effect orientation."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import warnings
import pandas as pd
import numpy as np
from scipy.special import ndtri

CONFIG={
    "MDD2025":("ID","EA","NEA","BETA","PVAL","IMPINFO",None),
    "GORD":("SNP","A1","A2","b","p",None,"freq"),
    "PUD":("SNP","A1","A2","b","p",None,"freq"),
    "IBS":("variant_id","effect_allele","other_allele","beta","p_value",None,"effect_allele_frequency"),
    "GSD":("variant_id","effect_allele","other_allele","odds_ratio","p_value","info","effect_allele_frequency"),
}


def panel(stage):
    scores=pd.concat([pd.read_csv(stage/"refs/ld"/(str(c)+".l2.ldscore.gz"),sep="\t") for c in range(1,23)])
    scores=scores[(scores.CHR.ne(6))|((scores.BP<25000000)|(scores.BP>34000000))]
    assert not scores.SNP.duplicated().any() and scores.L2.notna().all()
    return scores[["CHR","BP","SNP","L2"]].sort_values(["CHR","BP","SNP"]).reset_index(drop=True)


def run(stage, name):
    cols=CONFIG[name]; src=stage/"refs"/(name+".tsv.gz")
    info=json.loads((stage/"analysis"/(name+".source.json")).read_bytes())
    assert src.stat().st_size==info["local_bytes"]
    ref=panel(stage); ids=set(ref.SNP); obs=Counter(); kept=[]; nr=0
    with gzip.open(src,"rt") as f:
        while True:
            h=f.readline()
            if not h.startswith("##"):break
            nr+=1
    fields=[x for x in cols if x]
    if name=="MDD2025":fields+=["FCAS","FCON","NCAS","NCON"]
    used=pd.read_csv(src,sep="\t",skiprows=nr,usecols=fields,chunksize=220000,low_memory=False)
    for chunk in used:
        obs["source_rows"]+=len(chunk)
        d=chunk[chunk[cols[0]].isin(ids)].copy()
        obs["non_mhc_ld_id_rows"]+=len(d)
        if d.empty:continue
        d.rename(columns=dict(zip(cols[:5],["SNP","A1","A2","B","P"])),inplace=True)
        d["A1"]=d.A1.str.upper();d["A2"]=d.A2.str.upper()
        base=d.A1.isin(list("ACGT")) & d.A2.isin(list("ACGT")) & (d.A1!=d.A2)
        ambiguous=(d.A1+d.A2).isin(["AT","TA","CG","GC"])
        obs["non_biallelic"]+=int((~base).sum());obs["ambiguous"]+=int((base&ambiguous).sum())
        d=d[base&~ambiguous].copy()
        if cols[5]:
            ok=d[cols[5]].ge(.90)
            obs["info_below_or_missing"]+=int((~ok).sum());d=d[ok].copy()
        if name=="MDD2025":frq=(d.FCAS*d.NCAS+d.FCON*d.NCON)/(d.NCAS+d.NCON)
        else:frq=d[cols[6]]
        okay=frq.between(.01,.99)
        obs["maf_below_or_missing"]+=int((~okay).sum());d=d[okay].copy()
        ef=np.log(d.B) if name=="GSD" else d.B
        ok=np.isfinite(ef)&d.P.gt(0)&d.P.le(1)&((ef!=0)|(d.P==1))
        obs["bad_or_unsigned_p"]+=int((~ok).sum());d=d[ok].copy()
        d["Z"]=-ndtri(d.P/2)*np.sign(ef[ok])
        kept.append(d[["SNP","A1","A2","Z"]])
    allrows=pd.concat(kept,ignore_index=True);dups=allrows.SNP.duplicated(keep=False)
    obs["rows_with_duplicate_rsids_removed"]=int(dups.sum())
    sub=ref[["SNP"]].merge(allrows[~dups],on="SNP",how="inner",validate="1:1")
    dest=stage/"analysis"/(name+".munged.tsv.gz")
    sub.to_csv(dest,sep="\t",index=False,float_format="%.17g",compression={"method":"gzip","compresslevel":1})
    assert np.isfinite(sub.Z).all()
    obs["retained"]=len(sub); obs["ld_reference_autosomal_non_mhc"]=len(ref)
    (stage/"analysis"/(name+".qc.json")).write_text(json.dumps(dict(name=name,counts=dict(obs),method="Signed inverse-normal two-sided source P. A1 is the source effect allele. Exclude ambiguous/non-SNV, MHC chr6:25–34Mb inclusive, MAF<.01 and INFO<.9 when present; remove every copy of duplicate IDs."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("trait",choices=[*CONFIG,"ld"])
    a=p.parse_args()
    if a.trait=="ld":panel(a.stage).to_csv(a.stage/"analysis/ld.tsv.gz",sep="\t",index=False,float_format="%.17g")
    else:run(a.stage,a.trait)
