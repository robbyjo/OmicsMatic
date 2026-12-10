"""Join each published LTPI/PheCode chromosome by position and unordered allele pair."""
import argparse,csv,gzip,json,math
from contextlib import ExitStack
from itertools import zip_longest
from pathlib import Path
import numpy as np
import pandas as pd

COLUMNS="CHROM GENPOS ID ALLELE0 ALLELE1 A1FREQ N BETA SE LOG10P".split()
THRESHOLD=-math.log10(5e-8)


def chromosomes(path,stack):
    buf=stack.enter_context(path.open("rb"))
    while True:
        initial=buf.read(2);buf.seek(0)
        if initial!=b"\x1f\x8b":break
        buf=stack.enter_context(gzip.GzipFile(fileobj=buf,mode="rb"))
    stream=pd.read_csv(buf,sep="\t",usecols=COLUMNS,na_filter=False,chunksize=200000,
        dtype={"CHROM":str,"GENPOS":np.int64,"ID":str,"ALLELE0":str,"ALLELE1":str,"N":np.int64,
               "BETA":float,"SE":float,"LOG10P":float,"A1FREQ":float})
    prior=None;pieces=[]
    for chunk in stream:
        keys=chunk.CHROM.to_numpy()
        breaks=np.flatnonzero(keys[1:]!=keys[:-1])+1
        for block in np.split(np.arange(len(keys)),breaks):
            group=keys[block[0]]
            if prior is not None and group!=prior:
                yield prior,pd.concat(pieces,ignore_index=True);pieces=[]
            prior=group;pieces.append(chunk.iloc[block[0]:block[-1]+1])
    if pieces:yield prior,pd.concat(pieces,ignore_index=True)


def extract_targets(df,method,chrom,targets,writer):
    wanted=df[df.GENPOS.isin(targets.get(chrom,()))]
    for row in wanted.itertuples(index=False):
        writer.writerow([method,chrom,row.GENPOS,row.ID,row.ALLELE0,row.ALLELE1,format(row.BETA,".12g"),
                         format(row.SE,".12g"),format(row.LOG10P,".12g"),row.N,format(row.A1FREQ,".12g")])


def key_frame(df):
    lesser=df.ALLELE0<df.ALLELE1
    idx=pd.MultiIndex.from_arrays([df.GENPOS,np.where(lesser,df.ALLELE0,df.ALLELE1),np.where(lesser,df.ALLELE1,df.ALLELE0)])
    if not idx.is_unique:raise ValueError("Duplicated genomic position and allele pair")
    return idx


def compare(a,b):
    if a.CHROM.nunique()!=1 or b.CHROM.nunique()!=1:raise ValueError("Mixed chromosomes")
    ka=key_frame(a);kb=key_frame(b);ix=kb.get_indexer(ka);ok=ix>=0
    only_a=int(np.sum(~ok));only_b=len(b)-int(np.sum(ok))
    sa=a.iloc[np.flatnonzero(ok)];sb=b.iloc[ix[ok]]
    array=lambda d,k:d[k].to_numpy()
    a0=array(sa,"ALLELE0");a1=array(sa,"ALLELE1");b0=array(sb,"ALLELE0");b1=array(sb,"ALLELE1")
    aligned=(a0==b0)&(a1==b1);swapped=(a0==b1)&(a1==b0)
    if not np.all(aligned^swapped):raise ValueError("Ambiguous non-unique alleles")
    za=array(sa,"BETA");zb=array(sb,"BETA")*np.where(swapped,-1.,1.)
    pa=array(sa,"LOG10P");pb=array(sb,"LOG10P")
    if not (np.isfinite(za).all() and np.isfinite(zb).all() and np.isfinite(pa).all() and np.isfinite(pb).all()):raise ValueError("Nonfinite GWAS result")
    high=(pa>THRESHOLD)|(pb>THRESHOLD)
    aa=array(sa,"A1FREQ");ab=array(sb,"A1FREQ")
    return dict(raw_LTPI_rows=len(a),raw_PHECODE_rows=len(b),joined=len(sa),same_order=int(aligned.sum()),swapped=int(swapped.sum()),
                only_LTPI=only_a,only_PHECODE=only_b,disagreeing_ID=int(np.sum(array(sa,"ID")!=array(sb,"ID"))),
                max_harmonized_frequency_difference=float(np.max(np.abs(aa-np.where(swapped,1.-ab,ab)))),
                significant_LTPI_total=int((a.LOG10P>THRESHOLD).sum()),significant_PHECODE_total=int((b.LOG10P>THRESHOLD).sum()),
                both_significant=int(np.sum((pa>THRESHOLD)&(pb>THRESHOLD))),at_least_one_significant=int(high.sum()),
                same_effect_sign_among_one_or_both_significant=int(np.sum(high&(np.sign(za)==np.sign(zb)))),
                N_LTPI=[int(a.N.min()),int(a.N.max())],N_PHECODE=[int(b.N.min()),int(b.N.max())])


def run(stage,disease):
    target={}
    with (stage/"figure6-leads.tsv").open() as f:
        for row in csv.DictReader(f,delimiter="\t"):target.setdefault(row["chrom"],set()).add(int(row["pos"]))
    title=["method","chrom","pos","id","a0","a1","beta","se","logp","N","freq"]
    report={}
    with ExitStack() as st:
        f=st.enter_context((stage/(disease+"-figure-positions.tsv")).open("x"))
        out=csv.writer(f,delimiter="\t",lineterminator="\n");out.writerow(title)
        it=[chromosomes(stage/(disease+"_"+suffix+".txt.gz"),st) for suffix in ("LTPI","PHECODE")]
        for x,y in zip_longest(*it):
            if x is None or y is None or x[0]!=y[0] or x[0] in report:raise ValueError("Chromosome sets/order disagree")
            chrom=x[0]
            extract_targets(x[1],"LTPI",chrom,target,out);extract_targets(y[1],"PHECODE",chrom,target,out)
            report[chrom]=compare(x[1],y[1])
    sums={key:sum(r[key] for r in report.values()) for key in report[next(iter(report))] if key[0]!='N' and not key.startswith('max_')}
    with (stage/(disease+"-paired.json")).open("x") as f:json.dump(dict(disease=disease,threshold=5e-8,chromosomes=report,totals=sums),f,indent=2);f.write("\n")

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__);cli.add_argument("--stage",type=Path,required=True);cli.add_argument("--disease",required=True)
    a=cli.parse_args();run(a.stage,a.disease)
