"""Audit P123 published numerical results on the original hg19 effect allele."""
import argparse, collections, csv, json, math, re
from pathlib import Path
import numpy as np
from scipy.stats import chi2, norm, spearmanr
from study_sources import sheets

GROUPS = ("Japanese", "European", "African")

def read_tsv(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def variants(sheet):
    return [r for r in sheet if re.fullmatch(r"rs\d+", r.get("A", ""))]

def key(row):
    c,p=row["B"].replace(",","").replace(" ","").removeprefix("Chr.").split(":")
    ref,alt=row["C"].split("/")
    return c,int(p),ref,alt

def odds(text):
    return [float(x) for x in re.findall(r"[\d.]+",text or "")]

def write_profile(root,name,labels,matrix,rows,targets=()):
    path=root/"prepared"/name;path.mkdir(parents=True,exist_ok=True)
    np.savetxt(path/"cor.txt",matrix,fmt="%.17g")
    (path/"input.txt").write_text("".join(" ".join(map(str,r))+"\n" for r in rows))
    if targets:(path/"released.tsv").write_text("".join("\t".join(map(str,r))+"\n" for r in targets))
    return dict(studies=labels,rows=len(rows))

def leads(tables,data):
    result={}
    for sheet,name in [(2,"European"),(3,"African"),(4,"CrossPop")]:
        rows=variants(tables[sheet]);s=collections.Counter()
        for row in rows:
            r=data[name].get(key(row))
            if r is None:continue
            s["matched_hg19_and_both_alleles"]+=1
            po,lo,hi=odds(row["D"]);p1=float(row["E"]);p2=float(r["P"])
            for label,x,y in [("OR",float(r["OR"]),po),("lower_CI",math.exp(float(r["BETA"])-1.96*float(r["SE"])),lo),("upper_CI",math.exp(float(r["BETA"])+1.96*float(r["SE"])),hi)]:
                s[label+"_compatible_two_decimals"]+=abs(x-y)<=.005000001
            s["P_matches_rel_1e-8"]+=math.isclose(p1,p2,rel_tol=1e-8)
            s["both_genome_wide_significant"]+=(p1<5e-8 and p2<5e-8)
        result[str(sheet)]=dict(ancestry=name,rows=len(rows),labels=dict(collections.Counter(r["F"] for r in rows)),comparisons=dict(s))
    return result

def s7(root,tables,data,profiles):
    obs=[];rows=[];targets=[("variant","q","q_p")]
    for row in variants(tables[7]):
        k=key(row);eu=data["European"].get(k);jp=data["Japanese"].get(k)
        if not eu or not jp:continue
        b1,s1=float(eu["BETA"]),float(eu["SE"]);b2,s2=float(jp["BETA"]),float(jp["SE"])
        q=(b1-b2)**2/(s1**2+s2**2)
        rows.append([row["A"],b1,s1,b2,s2]);targets.append([row["A"],row["K"],row["L"]])
        obs.append([b1,b2,float(jp["P"]),float(row["I"]),q,float(row["K"]),chi2.sf(q,1),float(row["L"])])
    profiles["S7_EUR_JPN"]=write_profile(root,"S7_EUR_JPN",["European","Japanese"],np.eye(2),rows,targets)
    v=np.array(obs);cor=spearmanr(v[:,0],v[:,1])
    return dict(source_rows=len(variants(tables[7])),allele_matched=len(obs),source_nominal_JPN=int(sum(v[:,3]<.05)),release_nominal_JPN=int(sum(v[:,2]<.05)),nominal_JPN_and_direction_concordant=int(sum((v[:,2]<.05)&(v[:,0]*v[:,1]>0))),paper_prose_nominal_JPN=24,source_nominal_Q=int(sum(v[:,7]<.05)),derived_nominal_Q=int(sum(v[:,6]<.05)),Q_call_agreement=int(sum((v[:,7]<.05)==(v[:,6]<.05))),max_Q_error=float(max(abs(v[:,4]-v[:,5]))),max_Q_p_error=float(max(abs(v[:,6]-v[:,7]))),spearman_rho_release_logOR=float(cor[0]),spearman_p=float(cor[1]))

def disjoint(root,data,profiles):
    bins=collections.defaultdict(list);excluded=collections.Counter();result={}
    for k,c in data["CrossPop"].items():
        ds=c["Direction"];assert len(ds)==11
        if ds[-1]!="?":excluded["AMR_contributes_without_separate_summary"]+=1;continue
        src=[];bad=False
        for group,direction in zip(GROUPS,[ds[:2],ds[2:8],ds[8:10]]):
            if set(direction)=={"?"}:continue
            v=data[group].get(k)
            if v is None or v["Direction"]!=direction:bad=True;break
            src.append((group,v))
        if bad or len(src)<2:excluded["incomplete_or_fewer_than_two_subgroup_summaries"]+=1;continue
        bins[tuple(s[0] for s in src)].append((c,[s[1] for s in src]))
    for groups,items in bins.items():
        name="ancestry_"+"_".join(groups);obs=[];rows=[];targets=[("variant","beta","se","p")]
        for c,vs in items:
            b=np.array([float(v["BETA"])for v in vs]);se=np.array([float(v["SE"])for v in vs]);w=1/se**2
            mean=np.average(b,weights=w);sd=1/math.sqrt(sum(w));p=2*norm.sf(abs(mean/sd))
            rows.append([c["SNP"],*[x for pair in zip(b,se) for x in pair]]);targets.append([c[i]for i in ["SNP","BETA","SE","P"]])
            obs.append((abs(mean-float(c["BETA"])),abs(sd-float(c["SE"])),(p<5e-8)==(float(c["P"])<5e-8)))
        profiles[name]=write_profile(root,name,groups,np.eye(len(groups)),rows,targets)
        result[name]=dict(rows=len(rows),max_beta_difference=max(x[0]for x in obs),max_se_difference=max(x[1]for x in obs),genome_wide_call_agreement=sum(int(x[2])for x in obs))
    return result,dict(excluded)
def overlaps(root,tables,profiles):
    german=collections.defaultdict(list)
    for r in read_tsv(root/"source-slices/Andlauer.tsv"):german[r["variant_id"]].append(r)
    cohorts=[[int(r["B"].replace(",","")),int(r["C"].replace(",",""))]for r in tables[1][6:13]]
    assert cohorts[:2]==[[4888,10395],[14802,26703]]
    sums=np.sum(cohorts,axis=0);dup=sums-[27572,1436801]
    (ca,co),(ca2,co2)=cohorts[:2];ratio=math.sqrt(co*co2/(ca*ca2));rho=(dup[0]*ratio+dup[1]/ratio)/math.sqrt((ca+co)*(ca2+co2))
    source=variants(tables[6]);directions=collections.Counter();skip=collections.Counter();fit=collections.defaultdict(list)
    for row in source:
        k=key(row);vals=odds(row.get("H"))
        if len(vals)!=3 or row.get("I") in (None,"NA"):skip["missing_prior_OR_CI_or_P"]+=1;continue
        use=[r for r in german[row["A"]] if (r["chromosome"],int(r["base_pair_location"]))==k[:2] and {r["effect_allele"],r["other_allele"]}==set(k[2:])]
        if len(use)!=1:skip["missing_or_nonunique_2016_direct_alleles"]+=1;continue
        r=use[0];sign=1 if r["effect_allele"]==k[3] else -1;directions["as_deposited" if sign==1 else "flipped"]+=1
        beta=math.log(vals[0]);row_prefix=[row["A"],float(r["beta"])*sign,float(r["standard_error"]),beta]
        fit["ci"].append([*row_prefix,(math.log(vals[2])-math.log(vals[1]))/(2*1.96)])
        if beta!=0 and 0<float(row["I"])<1:fit["p"].append([*row_prefix,abs(beta)/norm.isf(float(row["I"])/2)])
        else:skip["unresolved_SE_from_rounded_OR_and_p"]+=1
    for sm,rr in fit.items():
        for name,cor in [("inferred",rho),("zero",0)]:
            label=f"overlap_{sm}_{name}";profiles[label]=write_profile(root,label,["Andlauer2016","IMSGC2019-rounded"],[[1,cor],[cor,1]],rr)
    eur_novel={r["A"] for r in variants(tables[2]) if r["F"]=="novel"}
    concordant=sum((odds(r["E"])[0]-1)*(odds(r["H"])[0]-1)>0 for r in source if r["A"] in eur_novel and len(odds(r["H"]))==3)
    return dict(rows=len(source),prior_nonmissing=sum(len(odds(r.get("H")))==3 for r in source),novel_eur_total=len(eur_novel),novel_eur_concordant_prior=concordant,directions=dict(directions),exclusions=dict(skip),reconstructed_rows={k:len(v)for k,v in fit.items()},eur_component_sum=sums.tolist(),eur_paper_unique=[27572,1436801],conditional_shared=dup.tolist(),conditional_rho=rho)

def main(root):
    root=root.resolve();tables=sheets(next((root/"refs").glob("*.xlsx")));data={};profiles={}
    for n in (*GROUPS,"CrossPop"):
        rows=read_tsv(root/"source-slices"/(n+".tsv"));data[n]={(r["CHR"],int(r["POS"]),r["NEA"],r["EA"]):r for r in rows};assert len(rows)==len(data[n])
    audit=leads(tables,data);audit["6"]=overlaps(root,tables,profiles);audit["7"]=s7(root,tables,data,profiles)
    cross,excluded=disjoint(root,data,profiles)
    result=dict(status="PASS",workbook_tables=audit,cross_population_reconstruction=cross,excluded_cross_population=excluded,profiles=profiles)
    (root/"STUDY-PUBLISHED.json").write_text(json.dumps(result,indent=2,allow_nan=False,default=float)+"\n")

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);main(p.parse_args().root)
