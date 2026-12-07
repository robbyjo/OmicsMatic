"""Compute public chr22 partial scores directly from phased VCF and compare both PLINK2 input panels."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
import subprocess
import numpy as np


def read_rows(p):
    with p.open("r") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def oracle(refs, work):
    vcf,=refs.glob("ALL.chr22*.vcf.gz")
    ids=subprocess.check_output(["bcftools","query","-l",str(vcf)],text=True).splitlines()
    fam=[s.split() for s in (work/"phase3.fam").read_text().splitlines()]
    assert len(ids)==2504 and ids==[r[1] for r in fam] and all(r[0]==r[1] and r[2:4]==['0','0'] for r in fam)
    models=sorted(p.stem for p in (work/"models").glob("*.dat"))
    traits=defaultdict(list)
    for i,name in enumerate(models):
        with (work/"models"/(name+".dat")).open() as f:
            next(f)
            for row in f:
                key,effect,other,weight=row.split()
                traits[key].append((i,effect,other,float(weight)))
    shape=(len(models),len(ids))
    sums=np.zeros(shape)
    dosage_sum=np.zeros(shape)
    observed=np.zeros(shape,dtype=np.int64)
    denom=np.zeros(len(models),dtype=np.int64)
    calls=Counter()
    matched=set()
    command=["bcftools","query","-i","ID=@"+str((work/"included-ids.txt").resolve()),
             "-f","%ID\\t%REF\\t%ALT[\\t%GT]\\n",str(vcf)]
    with subprocess.Popen(command,stdout=subprocess.PIPE) as proc:
        for line in proc.stdout:
            key,ref,alt,raw=line.rstrip(b"\n").split(b"\t",3)
            key=key.decode()
            if key not in traits:
                continue
            ref,alt=ref.decode(),alt.decode()
            if key in matched: raise ValueError(f"Duplicate VCF record {key}")
            matched.add(key)
            fields=raw+b"\t"
            if len(fields)!=len(ids)*4:
                raise ValueError(f"Unexpected diploid record width: {key}")
            g=np.frombuffer(fields,dtype=np.uint8).reshape((-1,4))
            alleles=g[:,[0,2]].astype(np.int16)
            assert np.isin(alleles,[46,48,49]).all() and np.isin(g[:,1],[47,124]).all() and (g[:,3]==9).all()
            missing=(alleles==46).any(axis=1)
            observed_alt=(alleles==49).sum(axis=1).astype(float)
            calls["observed"]+=int((~missing).sum())
            calls["missing"]+=int(missing.sum())
            calls["unphased"]+=int((g[:,1]==47).sum())
            if missing.any():
                observed_alt[missing]=np.nan
                imputed_alt=np.where(missing,np.nanmean(observed_alt),observed_alt)
            else:
                imputed_alt=observed_alt
            nonmissing_alleles=2*(~missing)
            for i,effect,other,w in traits[key]:
                if (effect,other)==(alt,ref):
                    dosage=imputed_alt
                elif (effect,other)==(ref,alt):
                    dosage=2-imputed_alt
                else:
                    raise ValueError(f"Allele mismatch {key}")
                sums[i]+=w*dosage
                dosage_sum[i]+=np.where(missing,0,dosage) if missing.any() else dosage
                observed[i]+=nonmissing_alleles
                denom[i]+=2
        if proc.wait()!=0:
            raise ValueError("bcftools query failed")
    assert set(traits)==matched
    return models, ids, sums, dosage_sum, observed, denom, dict(calls)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--refs",type=Path,required=True)
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--oracle",type=Path,required=True)
    args=p.parse_args()
    refs=args.refs.resolve();work=args.work.resolve()
    models,ids,sums,dosage_sum,observed,denom,calls=oracle(refs,work)
    with gzip.open(args.oracle,"wt",newline="") as f:
        out=csv.writer(f,delimiter="\t",lineterminator="\n")
        out.writerow(["model","FID","IID","ALLELE_CT","DENOM","NAMED_ALLELE_DOSAGE_SUM","SCORE1_AVG","SCORE1_SUM","profile_score"])
        for i,name in enumerate(models):
            for j,iid in enumerate(ids):
                mean=sums[i,j]/denom[i]
                out.writerow([name,iid,iid,observed[i,j],denom[i],dosage_sum[i,j],mean,sums[i,j],mean*observed[i,j]])
    dest=work/"original"
    dest.mkdir(exist_ok=True)
    def score_model(pair):
        i,name=pair
        values=[]
        with (work/"models"/(name+".dat")).open() as selected:
            next(selected)
            eligible_ids={row.split()[0] for row in selected}
        for source,folder in (("strict",work/"models"),("full",refs/"models")):
            prefix=dest/(source+"-"+name)
            cmd=["plink2","--bfile",str(work/"phase3"),"--score",str(folder/(name+".dat")),
                 "1","2","4","header","list-variants","cols=fid,nallele,denom,dosagesum,scoreavgs,scoresums",
                 "--threads","1","--memory","1024","--out",str(prefix)]
            f=Path(str(prefix)+".sscore")
            subprocess.run(cmd,stdout=subprocess.DEVNULL,check=True)
            r=read_rows(f)
            assert ids==[x["IID"] for x in r]==[x["#FID"] for x in r]
            assert np.array_equal([int(x["DENOM"]) for x in r], np.repeat(denom[i],len(ids)))
            assert np.array_equal([int(x["ALLELE_CT"]) for x in r],observed[i])
            assert np.array_equal([float(x["NAMED_ALLELE_DOSAGE_SUM"]) for x in r],dosage_sum[i])
            checks={}
            for field,expected in [("SCORE1_SUM",sums[i]),("SCORE1_AVG",sums[i]/denom[i])]:
                printed=np.array([float(x[field]) for x in r])
                err=np.abs(printed-expected)
                precision=np.power(10.0,np.floor(np.log10(np.maximum(1e-300,np.abs(printed))))-5)
                # PLINK2 .sscore rounds to six significant digits.
                assert np.all(err <= .501*precision+2e-13), (name,field,err.max())
                checks[field]=float(err.max())
            ids_used=Path(str(prefix)+".sscore.vars").read_text().splitlines()
            assert len(ids_used)*2==denom[i] and len(ids_used)==len(eligible_ids) and set(ids_used)==eligible_ids
            profile=np.array([float(x["SCORE1_AVG"])*int(x["ALLELE_CT"]) for x in r])
            checks["profile_score"]=float(np.max(np.abs(profile-sums[i]/denom[i]*observed[i])))
            values.append(dict(score_sha256=hashlib.sha256(f.read_bytes()).hexdigest(),max_abs=checks,used=len(ids_used)))
        assert values[0]==values[1], name
        return dict(model=name,people=len(ids),full_and_strict_plink_identical=True,original_used_ids_match=True,**values[0])
    with ThreadPoolExecutor(3) as pool:
        result=list(pool.map(score_model,enumerate(models)))
    record=dict(status="PASS",plink2=subprocess.check_output(["plink2","--version"],text=True).strip(),
                bcftools=subprocess.check_output(["bcftools","--version"],text=True).splitlines()[0],
                individuals=len(ids),models=len(models),scores=len(ids)*len(models),vcf_calls=calls,
                founders=len(ids),independent_oracle="Phased VCF genotype allele counts and a per-sample sum of matched allele dosage times deposited weight",
                max_absolute_plink_printed_sum=max(r["max_abs"]["SCORE1_SUM"] for r in result),
                all_partial_chromosome22=True,per_model=result)
    args.out.write_text(json.dumps(record,indent=2)+"\n")

if __name__=="__main__":
    main()
