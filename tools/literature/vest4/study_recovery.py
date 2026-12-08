"""Recover only score-missing alleles where every GENCODE47 missense mapping has the same finite original VEST4 score."""
import argparse,collections,csv,json,math,re,sqlite3
from pathlib import Path
import pandas as pd
from study_p103 import assess,raw_frame,save,tsv

def txbase(v):return re.sub(r"\.\d+$","",v)
def lookup(db,target):
    con=sqlite3.connect(db.resolve().as_uri()+"?mode=ro",uri=True);results=collections.defaultdict(set)
    sql="""SELECT DISTINCT original_input__chrom,original_input__pos,original_input__ref_base,original_input__alt_base,
                 base__all_mappings,vest__all FROM variant"""
    for chrom,pos,ref,alt,mapped,text in con.execute(sql):
        key=(chrom.removeprefix("chr") if hasattr(chrom,"removeprefix") else chrom[3:] if chrom.startswith("chr") else chrom,int(pos),ref,alt)
        if key not in target:continue
        entries=json.loads(text) if text else []
        codes=json.loads(mapped) if mapped else {}
        mis={txbase(m[3]) for gene in codes.values() for m in gene if m[3] and "MIS" in re.split("[,&|; ]+",str(m[2]))}
        tx={txbase(r[0]) for r in entries if r[0]};scores={r[1] for r in entries}
        finite=all(isinstance(s,(float,int)) and math.isfinite(s) for s in scores)
        accepted=bool(mis) and tx==mis and len(scores)==1 and finite
        results[key].add((next(iter(scores)) if accepted else None,len(mis),len(tx)))
    con.close()
    return {key:next(iter(values)) for key,values in results.items() if len(values)==1 and next(iter(values))[0] is not None}

def run(root,book,db):
    cols=["chrom","pos","ref","alt"];f=raw_frame(book,6).rename(columns={"VEST4":"score"})
    f["pos"]=pd.to_numeric(f.pos,errors="raise");f["score"]=pd.to_numeric(f.score,errors="raise")
    value=f.groupby(cols,dropna=False).score.count()
    target=set(value[value==0].index)
    used=lookup(db,target);assert len(target)==918 and set(used).issubset(target)
    p=root/"P103";records=[dict(zip(cols+["score","mapped_missense_transcripts","scored_transcripts"],[*k,*v])) for k,v in sorted(used.items())]
    tsv(p/"unanimous-module-scores.tsv",list(records[0]),records)
    score={k:v[0] for k,v in used.items()};blank=f.score.isna();before=assess(f)
    keys=list(f[cols].itertuples(index=False,name=None));f["score"]=f.score.fillna(pd.Series([score.get(k) for k in keys],index=f.index))
    after=assess(f);ids={v:str(i+1) for i,v in enumerate(sorted(f.subject_id.unique()))}
    pd.DataFrame(dict(unit=f.subject_id.map(ids),label=(f.cohort=="SDD").astype(int),score=f.score)).to_csv(p/"benchmark-unanimous_reference.tsv",sep="\t",index=False,na_rep="NA")
    save(root/"STUDY-RECOVERY-SENSITIVITY.json",dict(status="PASS",source="Original OpenCRAVAT VEST4 4.5.2 and GENCODE47 on submitted GRCh37 variants",
          original_missing_alleles=len(target),accepted_alleles=len(used),accepted_alleles_with_multiple_transcripts=sum(v[1]>1 for v in used.values()),
          recovered_observations=int((blank&f.score.notna()).sum()),remaining_missing_observations=int(f.score.isna().sum()),primary=before,sensitivity=after,
          restriction="Only entirely missing allele keys. The same finite score must occur for all GENCODE47-transcript base IDs whose mapped consequences include MIS. The scored and missense-mapped sets must be identical. Other mappings and the historical paper release may differ."))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("workbook",type=Path);p.add_argument("original_db",type=Path)
    a=p.parse_args();run(a.root,a.workbook,a.original_db)
