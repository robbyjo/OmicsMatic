"""Check the full-sample ANGSD estimates using the binomial score equation and the host POSIX sampler."""
import argparse
import csv
import ctypes
import json
import math
from pathlib import Path


def score_optimum(data,eps,revised):
    slopes=[f*(1-4*eps/3) if revised else f-eps for n,e,f in data]
    # Intersect the domains of the individual binomial probabilities.
    lo=-math.inf;hi=math.inf
    for b in slopes:
        if b==0:continue
        ends=sorted((-eps/b,(1-eps)/b))
        lo=max(lo,ends[0]);hi=min(hi,ends[1])
    if not math.isfinite(lo) or not math.isfinite(hi) or hi<=lo:
        raise ValueError("Unidentifiable model")
    def score(x):
        total=0.0
        for (n,e,_),b in zip(data,slopes,strict=True):
            prob=eps+x*b
            if e:total+=e*b/max(prob,1e-300)
            if n-e:total-=(n-e)*b/max(1-prob,1e-300)
        return total
    if score(lo)<=0:return lo
    if score(hi)>=0:return hi
    for _ in range(90):
        mid=(lo+hi)/2
        if score(mid)>0:lo=mid
        else:hi=mid
    return (lo+hi)/2


def reconstruct(file,seed):
    libc=ctypes.CDLL(None)
    libc.srand48.argtypes=[ctypes.c_long]
    libc.drand48.restype=ctypes.c_double
    libc.srand48(seed)
    panel={};records=[]
    for line in file.read_text().splitlines():
        fields=line.split()
        if fields[0]=="hapmap":
            panel[int(fields[1])]=(int(fields[2]),float(fields[4]))
        elif fields[0]=="counts":
            records.append(tuple(map(int,fields[1:])))
    result=[]
    for start in range(0,len(records),9):
        window=records[start:start+9]
        assert [r[1] for r in window]==list(range(-4,5))
        flank_e=flank_n=flank_s=0
        for pos,offset,*counts in window:
            n=sum(counts);major=counts.index(max(counts));e=n-max(counts)
            simulated=int(libc.drand48()>=1-e/n)
            if offset==0:
                allele,af=panel[pos];snp=(n,e,simulated,1-af if allele==major else af)
            else:flank_n+=n;flank_e+=e;flank_s+=simulated
        result.append((*snp,flank_n,flank_e,flank_s))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--profiles",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    profiles=moment_checks=likelihood_checks=windows=0
    max_mom=max_ml=0.0
    for folder in sorted(a.profiles.iterdir()):
        meta=json.loads((folder/"comparison.json").read_bytes())
        obs=reconstruct(folder/"source-sites.tsv",meta["seed"])
        assert len(obs)==meta["matching_windows"]>0
        rows=list(csv.DictReader((folder/"native/results.tsv").open(),delimiter="\t"))
        all_eps=sum(r[5] for r in obs)/sum(r[4] for r in obs)
        for row in rows:
            sampled=row["method"]=="2";revised=row["likelihood"]=="new_llh"
            data=[(1 if sampled else r[0],r[2] if sampled else r[1],r[3]) for r in obs]
            eps=sum(r[6] for r in obs)/(8*len(obs)) if sampled else all_eps
            mean_f=math.fsum(r[2] for r in data)/len(data)
            mean_e=math.fsum(e/n for n,e,f in data)/len(data)
            mom=(mean_e-all_eps)/(mean_f*(1-4*all_eps/3) if revised else mean_f-all_eps)
            error=abs(mom-float(row["MoM"]))
            # The original site diagnostic writes frequencies with six decimal digits.
            assert error<2e-6,("moments",error)
            max_mom=max(max_mom,error);moment_checks+=1
            if not (meta["skip_method1_ml"] and not sampled):
                error=abs(score_optimum(data,eps,revised)-float(row["ML"]))
                assert error<2.5e-5,("score root",error)
                max_ml=max(max_ml,error);likelihood_checks+=1
        windows+=len(obs);profiles+=1
    out={"status":"PASS","profiles":profiles,"reconstructed_site_windows_across_profiles":windows,
         "independent_full_sample_moment_checks":moment_checks,"independent_full_sample_ml_checks":likelihood_checks,
         "maximum_absolute_mom_difference":max_mom,"maximum_absolute_ml_difference":max_ml,
         "method":"Reconstructed the major base, flank and central errors, and POSIX draws directly from original per-position counts. Solved the monotone binomial score equation independently by bisection on the intersection of valid probability intervals. Summaries combine all profiles without identifying individuals.",
         "precision":"Original site export prints frequencies to six decimals and original ML uses a relative 1e-4 optimizer tolerance."}
    with a.out.open("x") as f:json.dump(out,f,indent=2);f.write("\n")
    print(profiles,moment_checks,likelihood_checks,"independent full-sample checks")


if __name__=="__main__":
    main()
