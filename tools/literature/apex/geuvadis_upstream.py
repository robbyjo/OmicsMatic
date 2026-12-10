"""Verify APEX cis and meta output against observed-donor regression and document source boundaries."""
import argparse
import csv
import gzip
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()

def rows(path):
    with (gzip.open(path,"rt") if path.suffix==".gz" else path.open()) as f:
        return list(csv.DictReader(f,delimiter="\t"))

def triple(row, names):
    return tuple(float(row[key]) for key in names)

class Comparison:
    def __init__(self):
        self.count=0
        self.largest=[0.,0.,0.]
        self.within=0

    def observe(self, observed, expected):
        if not all(map(math.isfinite,(*observed,*expected))) or not 0<observed[2]<=1 or not 0<expected[2]<=1:
            raise ValueError("Nonfinite or invalid effect, standard error or P")
        diff=[abs(observed[0]-expected[0]),abs(observed[1]-expected[1]),abs(math.log10(observed[2])-math.log10(expected[2]))]
        self.count+=1
        self.largest=[max(a,b) for a,b in zip(self.largest,diff)]
        self.within+=int(all(a<=b for a,b in zip(diff,(1e-4+.001*abs(expected[0]),1e-4+.001*expected[1],.05))))

    def report(self):
        return {"comparisons":self.count,"within_tolerance":self.within,
                "max_abs_beta":self.largest[0],"max_abs_se":self.largest[1],"max_abs_log10p":self.largest[2]}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ("input","raw_regression","standardized_regression","original","runtime"):
        ap.add_argument(name,type=Path)
    args=ap.parse_args()
    reference={}
    for label,directory in (("raw",args.raw_regression),("standardized",args.standardized_regression)):
        reference[label]={(r["gene"],r["variant"]):r for r in rows(directory/"individual-marginal.tsv")}
    universe=set(reference["raw"])
    if len(universe)!=797 or universe!=set(reference["standardized"]):
        raise ValueError("Unexpected independent regression universe")
    units={}
    raw_scores={(r["gene"],r["variant"],r["study"]):r for r in rows(args.raw_regression/"scores.tsv")}
    z_scores={(r["gene"],r["variant"],r["study"]):r for r in rows(args.standardized_regression/"scores.tsv")}
    for group in ("A","B"):
        prefix=args.original/group
        tab=rows(prefix/"cohort.cis_long_table.txt.gz")
        header=rows(prefix/"cohort.cis_gene_table.txt.gz")
        if len(tab)!=len(universe): raise ValueError("Original cis missing window rows")
        beta,se=[],[]
        for r in tab:
            variant=":".join(r[k] for k in ("#chrom","pos","ref","alt"))
            a=raw_scores[r["gene"],variant,group]
            u,v,rss,df=triple(a,("score","variance","null_rss"))+(float(a["null_df"]),)
            beta.append(abs(float(r["beta"])-u/v))
            se.append(abs(float(r["se"])-math.sqrt((rss-u*u/v)/((df-1)*v))))
        gene_sd=[]
        for r in header:
            v=next(a for (g,_,st),a in z_scores.items() if g==r["gene"] and st==group)
            gene_sd.append(abs(float(r["resid_sd"])-math.sqrt(float(v["null_rss"])/(int(v["n"])-1))))
        units[group]={"raw_cis_rows":len(tab),"max_abs_beta":max(beta),"max_abs_se":max(se),
                      "max_abs_resid_sd_from_standardized_trait":max(gene_sd)}
    masks={}
    marginal={}
    for mode in ("ivw0","ivw1"):
        path=args.original/mode/"meta.cis_meta.svar.tsv"
        stat={l:Comparison() for l in reference}
        observed=set()
        for r in rows(path):
            key=(r["gene"],":".join(r[k] for k in ("#chr","pos","ref","alt")))
            if key in observed or key not in universe: raise ValueError(f"Unexpected marginal row {key}")
            observed.add(key)
            for l,table in reference.items():
                stat[l].observe(triple(r,("beta","se","pval")),triple(table[key],tuple(mode+"_"+v for v in ("beta","se","p"))))
        if stat["standardized"].within!=stat["standardized"].count: raise ValueError(f"{mode} exceeds regression tolerance")
        absent=sorted(universe-observed)
        for g,v in absent:
            if int(v.split(":")[1])!=max(int(k[1].split(":")[1]) for k in universe if k[0]==g): raise ValueError("Nonterminal missing variant")
        if len(absent)!=8 or len({g for g,v in absent})!=8:raise ValueError("Expected one omitted terminal variant per gene")
        masks[mode]=[{"gene":g,"variant":v} for g,v in absent]
        marginal[mode]={"file_sha256":digest(path),"comparison":{k:s.report() for k,s in stat.items()}}
    # Dosage equality is checked on every donor before crediting identical values for two distinct variant identifiers.
    by_variant=defaultdict(list)
    for group in ("A","B"):
        with gzip.open(args.input/group/"geno.vcf.gz","rt") as f:
            for line in f:
                if line.startswith("#"): continue
                a=line.rstrip().split("\t")
                variant=":".join(a[k] for k in (0,1,3,4))
                gen=[x.split(":")[0].replace("|","/").split("/") for x in a[9:]]
                by_variant[variant].extend(sum(map(int,y)) for y in gen)
    joint={}
    ref={(v["gene"],int(v["signal"])):v for v in rows(args.standardized_regression/"individual-joint.tsv")}
    for mode in ("step","step-back"):
        path=args.original/mode/"meta.cis_meta.stepwise.tsv"
        j=Comparison()
        ties=[]
        outside=[]
        exact=0
        seen=set()
        for r in rows(path):
            key=(r["#gene"],int(r["signal"].split(":")[0]))
            if key in seen: raise ValueError("Duplicate stepwise signal")
            seen.add(key)
            a=ref[key]
            v=r["variant"].replace("_",":")
            if v==a["variant"]:
                exact+=1
            else:
                if len(by_variant[v])!=445 or by_variant[v]!=by_variant[a["variant"]]: raise ValueError("Distinct non-equivalent selected signals")
                ties.append({"gene":key[0],"rank":key[1],"upstream":v,"r":a["variant"],"identical_alt_dosages":445})
            before=j.within
            measured=triple(r,("beta","se","pval_joint"))
            expected=triple(a,("beta","se","p"))
            j.observe(measured,expected)
            if j.within==before:
                outside.append({"gene":key[0],"rank":key[1],"upstream_variant":v,"upstream_beta_se_p":measured,"individual_beta_se_p":expected})
        if seen!=set(ref): raise ValueError("Different gene or selection rank")
        joint[mode]={"sha256":digest(path),"exact_ranked_identities":exact,"other_identities":ties,"outside_prespecified_tolerance":outside,"joint_regressions":j.report()}
    print(json.dumps({"runtime_sha256":digest(args.runtime),"status":("PASS" if not any(v["outside_prespecified_tolerance"] for v in joint.values()) else "Joint numerical differences retained"),"regression_engine":"Independent individual-level R QR fits",
        "tolerance":"beta and SE absolute 0.0001 plus 0.001 of absolute reference value; absolute log10(P) 0.05",
        "individual_score_records":len(raw_scores),"cohort":units,"marginal":marginal,"selected":joint,
        "missing_from_original_marginal":masks,"comparator_sha256":digest(Path(__file__))},indent=2))

if __name__=="__main__":
    main()
