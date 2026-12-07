"""Qualify packaged CAVIAR on released summary statistics using exhaustive independent cofactors."""
import argparse
import csv
import hashlib
import itertools
import json
import math
import os
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess

from original_direct import PLANS

def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()

def tab(path):
    with path.open() as file:
        return list(csv.DictReader(file, delimiter="\t"))

def read_original(prefix, histogram):
    rows = [line.split() for line in Path(str(prefix) + "_post").read_text().splitlines()]
    if rows[0][0] == "SNP_ID":
        rows = rows[1:]
    return ([r[0] for r in rows], [[float(x) for x in r[1:]] for r in rows],
            Path(str(prefix) + "_set").read_text().splitlines(),
            list(map(float, Path(str(prefix) + "_hist").read_text().split())) if histogram else [],
            float(Path(str(prefix) + ".log").read_text()))

def terms(ix, z, r, variance, ridge):
    if not ix:
        return 0.
    a = [1 + variance * (r[i][i] + ridge) for i in ix]
    x = [z[i] for i in ix]
    if len(ix) == 1:
        det, numerator = a[0], x[0] ** 2
    elif len(ix) == 2:
        q = variance * r[ix[0]][ix[1]]
        det = a[0] * a[1] - q*q
        numerator = a[1]*x[0]**2 + a[0]*x[1]**2 - 2*q*x[0]*x[1]
    elif len(ix) == 3:
        i, j, k = ix
        u, v, w = variance*r[i][j], variance*r[i][k], variance*r[j][k]
        aa, bb, cc = a
        xx, yy, zz = x
        det = aa*bb*cc + 2*u*v*w - aa*w*w - bb*v*v - cc*u*u
        numerator = ((bb*cc-w*w)*xx*xx + (aa*cc-v*v)*yy*yy + (aa*bb-u*u)*zz*zz
                     + 2*((v*w-u*cc)*xx*yy + (u*w-v*bb)*xx*zz + (u*v-aa*w)*yy*zz))
    else:
        raise ValueError("This independent comparison supports up to three causal variants")
    return .5*(variance*numerator/det - math.log(det))

def require_close(a, b, label, relative=1e-9, absolute=1e-12):
    if not math.isclose(a,b,rel_tol=relative,abs_tol=absolute):
        raise ValueError(f"{label}: {a} differs from {b}")

def qualify(job):
    root,name,version,zfile,ldfile,prefix,k,rho,gamma,has_hist,jar=job
    result=root/"fits"/version/name
    result.parent.mkdir(parents=True,exist_ok=True)
    cmd=["java","-XX:ActiveProcessorCount=2","-Xmx650m","-jar",str(jar),"caviar","finemap",
         "--alignment","raw","--z",str(zfile),"--ld",str(ldfile),"--max-causal",str(k),"--rho",str(rho),
         "--gamma",str(gamma),"--model-version",version,"--configurations","true","--out",str(result)]
    run=subprocess.run(cmd,capture_output=True,text=True,timeout=420)
    if run.returncode:
        raise ValueError(str((name,version,run.returncode,run.stderr[-1200:])))
    summary=tab(result/"summary.tsv")[0]
    ids,z=zip(*[line.split() for line in zfile.read_text().splitlines()])
    z=list(map(float,z))
    ld=[list(map(float,line.split())) for line in ldfile.read_text().splitlines()]
    n=len(ids)
    d={"2.0":5.7,"2.2":5.2}[version]
    ridge=float(summary["ld_ridge"])
    bf={ix:terms(ix,z,ld,d,ridge) for depth in range(k+1) for ix in itertools.combinations(range(n),depth)}
    logs={ix:b + len(ix)*math.log(gamma) + (n-len(ix))*math.log1p(-gamma) for ix,b in bf.items()}
    peak=max(logs.values())
    norm=math.log(math.fsum(math.exp(w-peak) for w in logs.values()))+peak
    probabilities={ix:math.exp(w-norm) for ix,w in logs.items()}
    require_close(float(summary["log_evidence"]),norm,"log evidence")
    cfg=tab(result/"configurations.tsv")
    if len(cfg)!=len(bf) or int(summary["configurations"])!=len(bf):
        raise ValueError("Configuration counts differ")
    seen=set()
    max_bf=max_prob=0.
    for row in cfg:
        ix=tuple(int(i)-1 for i in row["input_indices"].split(",") if i)
        if ix in seen or int(row["causal_count"])!=len(ix):
            raise ValueError("Duplicate or incorrect configuration")
        seen.add(ix)
        b,p=float(row["log_bayes_factor"]),float(row["posterior"])
        require_close(b,bf[ix],"configuration log BF",absolute=5e-12)
        require_close(p,probabilities[ix],"configuration P",absolute=5e-12)
        max_bf=max(max_bf,abs(b-bf[ix]))
        max_prob=max(max_prob,abs(p-probabilities[ix]))
    posterior=tab(result/"posterior.tsv")
    if [r["rsid"] for r in posterior]!=list(ids):
        raise ValueError("Posterior axes differ")
    pips=[math.fsum(w for ix,w in probabilities.items() if i in ix) for i in range(n)]
    mass=math.fsum(pips)
    included=[i for i,r in enumerate(posterior) if r["selected"]=="true"]
    chosen=set(included)
    selected=[ids[i] for i in included]
    if [r["rsid"] for r in tab(result/"credible-set.tsv")]!=selected:
        raise ValueError("Native set files differ")
    max_pip=0.
    for i,row in enumerate(posterior):
        p=float(row["causal_posterior"])
        require_close(p,pips[i],"PIP");require_close(float(row["set_weight"]),pips[i]/mass,"set weight")
        max_pip=max(max_pip,abs(p-pips[i]))
    hist=[math.fsum(w for ix,w in probabilities.items() if len(ix)==j) for j in range(k+1)]
    for r,correct in zip(tab(result/"count-histogram.tsv"),hist,strict=True):
        require_close(float(r["posterior"]),correct,"histogram")
    def covered(nonempty):
        return math.fsum(w for ix,w in probabilities.items() if (ix or not nonempty) and chosen.issuperset(ix))
    coverage=math.fsum(pips[i]/mass for i in chosen)
    for field,value in [("selected_set_weight",coverage),("all_causal_in_set",covered(False)),
                        ("all_causal_in_set_given_nonempty",covered(True)/math.fsum(hist[1:]))]:
        require_close(float(summary[field]),value,field)
    ordered=sorted(range(n),key=lambda i:-pips[i])
    theoretical=0.
    for rank,i in enumerate(ordered,1):
        theoretical+=pips[i]/mass
        if theoretical>=rho:
            break
    if rank!=len(chosen) or any(pips[i] < pips[ordered[rank-1]]-1e-12 for i in chosen):
        raise ValueError("Native credible set differs from independent posterior ranking")
    details=dict(name=name,version=version,n=n,max_causal=k,rho=rho,gamma=gamma,ld_ridge=ridge,
                 full_ld_positive_definite=summary["positive_definite_ld"]=="true",
                 near_singular_configs=int(summary["near_singular_configurations"]),configurations=len(bf),
                 credible_set_size=len(chosen),selected_set_weight=coverage,
                 all_causal_in_set_given_nonempty=float(summary["all_causal_in_set_given_nonempty"]),
                 max_abs_configuration_log_bf_error=max_bf,max_abs_configuration_posterior_error=max_prob,
                 max_abs_pip_error=max_pip,log_evidence=norm,z_sha256=digest(zfile),ld_sha256=digest(ldfile))
    if name=="igap-two":
        details["original_comparison"]=("original_2.0_aborted_singular_inverse" if version=="2.0" else
                                        "original_2.2_incoherent_count_posterior")
        return details
    orig_ids,vals,orig_set,orig_hist,likelihood=read_original(prefix,has_hist)
    if orig_ids!=list(ids):
        raise ValueError("Original axes differ")
    errors=[abs(pips[i]-v[1]) for i,v in enumerate(vals)]
    errs_w=[abs(pips[i]/mass-v[0]) for i,v in enumerate(vals)]
    mismatch=[]
    for i,v in enumerate(vals):
        for label,a,b in [("PIP",pips[i],v[1]),("normalized mass",pips[i]/mass,v[0])]:
            if not math.isclose(a,b,rel_tol=6e-6,abs_tol=5e-12):
                mismatch.append(label)
    if any(not math.isclose(a,b,rel_tol=6e-6,abs_tol=5e-12) for a,b in zip(hist,orig_hist)):
        mismatch.append("histogram")
    if set(orig_set)!=set(selected):
        mismatch.append("set membership")
    if not math.isclose(math.exp(norm),likelihood,rel_tol=6e-6,abs_tol=5e-12):
        mismatch.append("evidence")
    details.update(original_comparison="discrepancy" if mismatch else "matches_printed_original",
                   discrepancy_fields=sorted(set(mismatch)),original_selected_size=len(orig_set),
                   original_set_symmetric_difference=len(set(orig_set)^set(selected)),original_likelihood=likelihood,
                   original_max_abs_pip_difference=max(errors),original_max_abs_set_weight_difference=max(errs_w))
    return details

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["root","original","ldlr","jar","out"]:
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args()
    jobs=[]
    for v in ["2.0","2.2"]:
        for name,(ds,k,rho,gamma,hist) in PLANS.items():
            base=a.original/"inputs"/ds
            jobs.append((a.root,name,v,base/"z.tsv",base/"ld.txt",a.original/"direct-final"/v/name/"model",k,rho,gamma,hist,a.jar))
        for k in [1,2]:
            base=a.ldlr/"inputs"
            jobs.append((a.root,"ldlr-"+str(k),v,base/"locus.z",base/"locus.ld",a.ldlr/f"rfit-{v}-{k}"/"caviar",k,.95,.01,True,a.jar))
    with ThreadPoolExecutor(max_workers=3) as workers:
        results=list(workers.map(qualify,jobs))
    doc=dict(scope="Public upstream human DDB1, Cardiogenics and IGAP examples and measured GEUVADIS LDLR cis-expression. Includes explicitly transformed or subset controls.",
             oracle="Independent full enumeration with closed-form cofactors for one, two and three causal variants, returning the null, marginal and joint probabilities.",
             jar_sha256=digest(a.jar),original_tolerance="Relative 6e-6 or absolute 5e-12 for six significant printed digits.",
             tested_fits=len(results),configuration_posteriors_checked=sum(x["configurations"] for x in results),
             reported_original_matches=sum(x["original_comparison"]=="matches_printed_original" for x in results),
             results=results)
    a.out.write_text(json.dumps(doc,indent=2,allow_nan=False)+"\n")
    print({k:v for k,v in doc.items() if k not in ("results","scope","oracle")})
    for row in results:
        if row["original_comparison"]!="matches_printed_original":
            print(row["name"],row["version"],row["original_comparison"],row.get("discrepancy_fields",[]))

if __name__=="__main__":
    main()
