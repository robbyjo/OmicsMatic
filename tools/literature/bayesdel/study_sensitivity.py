"""Re-evaluate published case ranking after restoring source scores absent from the public workbook."""
import argparse
from pathlib import Path
import pandas as pd
from study_paper import assess,dump

def run(root):
    p=root/"P103"
    s=pd.read_csv(p/"S5-private.tsv",sep="\t",dtype={"chrom":str});keys=["chrom","pos","ref","alt"]
    v=pd.read_csv(p/"author-score-qualification.tsv",sep="\t",dtype={"chrom":str})
    assert len(v)==len(v[keys].drop_duplicates())
    t=s.merge(v[keys+["author_score"]],on=keys,validate="many_to_one",how="left")
    both=t.BayesDel_noAF.notna()&t.author_score.notna();assert (t.loc[both,"BayesDel_noAF"]-t.loc[both,"author_score"]).abs().max()<1e-6
    prior=assess(t)
    count=int((t.BayesDel_noAF.isna()&t.author_score.notna()).sum())
    t["BayesDel_noAF"]=t.BayesDel_noAF.fillna(t.author_score)
    after=assess(t)
    ordinal={v:str(i+1) for i,v in enumerate(sorted(t.subject_id.unique()))}
    pd.DataFrame(dict(unit=t.subject_id.map(ordinal),label=t.cohort.eq("SDD").astype(int),score=t.BayesDel_noAF)).to_csv(p/"benchmark-reference-recovered.tsv",sep="\t",index=False,na_rep="NA")
    result=dict(status="PASS",primary_deposited=prior,secondary_reference_recovered=after,variant_rows_recovered=count,submitted_rows_still_missing=int(t.BayesDel_noAF.isna().sum()),source_flavor="BayesDel noAF, author 2017-08-24, GRCh37",
        warning="The workbook preserves its original missingness. The additional scores in this separately identified sensitivity come from the author's coordinate-matched reference.")
    dump(root/"STUDY-SENSITIVITY.json",result)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);a=p.parse_args();run(a.root)
