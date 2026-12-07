"""Check fixed normal/uniform posteriors independently on the measured Pasilla subset."""
import argparse
import csv
import json
import math
from pathlib import Path

SQRT2=math.sqrt(2)
ROOT2PI=math.sqrt(2*math.pi)


def cdf(x):
    return .5*math.erfc(-x/SQRT2)


def phi(x):
    return math.exp(-.5*x*x)/ROOT2PI


def interval_mass(lo,hi):
    if hi<=lo:return 0.0
    if lo>0:return .5*(math.erfc(lo/SQRT2)-math.erfc(hi/SQRT2))
    return cdf(hi)-cdf(lo)


def normal_component(x,s,mu,tau):
    variance=s*s+tau*tau
    likelihood=phi((x-mu)/math.sqrt(variance))/math.sqrt(variance)
    pm=(mu*s*s+x*tau*tau)/variance
    sd=s*tau/math.sqrt(variance)
    return likelihood,pm,sd*sd,lambda z:cdf((z-pm)/sd) if sd else float(z>=mu),sd==0 and mu==0


def uniform_component(x,s,a,b):
    if a==b:return normal_component(x,s,a,0.0)
    lo,hi=(a-x)/s,(b-x)/s
    norm=interval_mass(lo,hi)
    shift=(phi(lo)-phi(hi))/norm
    mean=x+s*shift
    variance=s*s*(1+(lo*phi(lo)-hi*phi(hi))/norm-shift*shift)
    return norm/(b-a),mean,variance,lambda z: interval_mass(lo,min(hi,(z-x)/s))/norm,False


def quantile(q,mix,prob):
    def p(y):return sum(pj*c[3](y) for pj,c in zip(prob,mix))
    lo,hi=-1.0,1.0
    while p(lo)>=q:lo*=2
    while p(hi)<q:hi*=2
    for _ in range(100):
        mid=(lo+hi)/2
        if p(mid)>=q:hi=mid
        else:lo=mid
    return hi


def table(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))


def ranked(values):
    order=sorted(range(len(values)),key=values.__getitem__)
    total=0;ans=[0.0]*len(values)
    for rank,i in enumerate(order,1):
        total+=values[i];ans[i]=total/rank
    return ans


def audit(root,name):
    folder=root/name;actual=table(folder/"results.tsv");priors=table(folder/"prior.tsv")
    observed_weights=table(folder/"weights.tsv");cis=table(folder/"intervals.tsv")
    errors={};calculated=[]
    for i,row in enumerate(actual):
        x,s=float(row["betahat"]),float(row["sebetahat"])
        mix=[];weights=[]
        for item in priors:
            c=(normal_component(x,s,float(item["mean"]),float(item["sd"])) if "mean" in item else
               uniform_component(x,s,float(item["a"]),float(item["b"])))
            mix.append(c);weights.append(float(item["weight"])*c[0])
        total=sum(weights);weights=[v/total for v in weights]
        got=[float(v) for k,v in observed_weights[i].items() if k!="id"]
        errors["component_weight"]=max(errors.get("component_weight",0.0),max(abs(a-b) for a,b in zip(weights,got)))
        pm=sum(w*c[1] for w,c in zip(weights,mix))
        sd=math.sqrt(sum(w*(c[2]+(c[1]-pm)**2) for w,c in zip(weights,mix)))
        zero=sum(w for w,c in zip(weights,mix) if c[4])
        neg=sum(w*c[3](0) for w,c in zip(weights,mix) if not c[4])
        pos=1-zero-neg
        calculated.append(dict(PosteriorMean=pm,PosteriorSD=sd,NegativeProb=neg,PositiveProb=pos,lfdr=zero,
                               lfsr=zero+min(neg,pos)))
        for col,q in (("lower",.025),("upper",.975)):
            value=quantile(q,mix,weights)
            errors["credible_bound"]=max(errors.get("credible_bound",0),abs(float(cis[i][col])-value))
    for measure,rank in (("lfdr","qvalue"),("lfsr","svalue")):
        for v,z in zip(calculated,ranked([a[measure] for a in calculated])):v[rank]=z
    for r,values in zip(actual,calculated):
        for key,value in values.items():errors[key]=max(errors.get(key,0),abs(float(r[key])-value))
    if any(v>(.003 if k=="credible_bound" else 2e-9) for k,v in errors.items()):
        raise ValueError("Closed form differs: "+str(errors))
    return dict(profile=name,rows=len(actual),components=len(priors),max_absolute_errors=errors,
                original_ashci_uniroot_tolerance=.001,original_ashci_round_significant_digits=4)


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--original",required=True,type=Path);ap.add_argument("--out",required=True,type=Path)
    a=ap.parse_args()
    result={"status":"PASS","measured_profile":"72 finite Pasilla RNA-seq gene log2 effects and standard errors",
            "profiles":[audit(a.original,n) for n in ("fixed-normal","fixed-uniform")]}
    a.out.write_text(json.dumps(result,indent=2)+"\n")
