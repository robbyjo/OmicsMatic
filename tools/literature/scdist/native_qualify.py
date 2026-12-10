"""Check native scDist distances, published table arithmetic, and signed R plot data."""
import argparse
import array
from bisect import bisect_left, bisect_right
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys


def sha(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def table(file):
    with file.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def run(cmd, log):
    with log.open("w") as stream:
        subprocess.run([str(x) for x in cmd],stdout=stream,stderr=subprocess.STDOUT,check=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for field in ("jar","reference","out"):p.add_argument("--"+field,type=Path,required=True)
    a=p.parse_args()
    ref,work,jar=a.reference.resolve(),a.out.resolve(),a.jar.resolve()
    work.mkdir()
    base=["java","-jar",jar,"scdist"]
    command=base+["summarize-pcs","--components",ref/"components.tsv","--loadings",ref/"loadings.tsv","--seed","2026"]
    run(command+["--out",work/"native"],work/"native.log")
    run(command+["--out",work/"repeat"],work/"repeat.log")
    run(command+["--truncate","true","--out",work/"truncated"],work/"truncated.log")
    trunc={r["cluster"]:r for r in table(work/"truncated/results.tsv")}
    results={r["cluster"]:r for r in table(work/"native/results.tsv")}
    expected=table(ref/"results.tsv")
    original_prior=table(ref/"priors.tsv")
    native_prior=table(work/"native/priors.tsv")
    samples=array.array("d")
    with (ref/"posterior.f64").open("rb") as stream:samples.fromfile(stream,100000*len(expected))
    if sys.byteorder!="little":samples.byteswap()
    cases={}
    for i,r in enumerate(expected):
        cluster=r["cluster"];v=results[cluster]
        exact={k:abs(float(v[k])-float(r[k])) for k in ("D.hat","D.se","W","W.max")}
        post=samples[i*100000:(i+1)*100000]
        ranks={}
        for col,q,direct in (("D.post.med",.5,"median"),("D.post.lb",.025,"lower"),("D.post.ub",.975,"upper")):
            value=float(v[col])
            lo,hi=bisect_left(post,value)/len(post),bisect_right(post,value)/len(post)
            ranks[col]=dict(native=value,original=float(r[direct]),target=q,reference_cdf_left=lo,reference_cdf_right=hi,
                            cdf_error=max(0.,lo-q,q-hi))
        tails={}
        for k in ("p.sum","p.max"):
            own=float(v[k]);gold=float(r[k+".large"])
            mc_se=math.sqrt(gold*(1-gold)*(1/100000+1/400000))
            tol=6*mc_se+2/100001
            tails[k]=dict(native=own,original=float(r[k]),large_reference=gold,absolute_difference=abs(own-gold),
                          monte_carlo_tolerance=tol,passed=abs(own-gold)<=tol)
        fitted_prior=[z for z in native_prior if z["cluster"]==cluster]
        ref_prior=[z for z in original_prior if z["cluster"]==cluster]
        assert len(fitted_prior)==len(ref_prior) and fitted_prior
        max_weight=max(abs(float(x["weight"])-float(y["weight"])) for x,y in zip(fitted_prior,ref_prior))
        max_grid=max(abs(float(x[k])-float(y[k])) for x,y in zip(fitted_prior,ref_prior) for k in ("a","b"))
        t=trunc[cluster]
        truncated_ok=all(t[k]==v[k] for k in v if k!="D.hat") and abs(float(t["D.hat"])-max(0.,float(r["D.hat"])))<1e-10
        cases[cluster]=dict(prior_components=len(ref_prior),max_abs_prior_weight_difference=max_weight,
                           max_abs_prior_endpoint_difference=max_grid,truncate_verified=truncated_ok,pcs=int(r["pcs"]),cells=int(r["cells"]),deterministic_differences=exact,
                           posterior=ranks,null_test=tails,
                           passed=max(exact.values())<1e-8 and truncated_ok and max_weight<1e-7 and max_grid<1e-10 and max(k["cdf_error"] for k in ranks.values())<.02 and
                             all(z["passed"] for z in tails.values()))
    genes=lambda rows,k:{(r["cluster"],r["gene"]):float(r[k]) for r in rows}
    g1=genes(table(ref/"genes.tsv"),"effect");g2=genes(table(work/"native/genes.tsv"),"beta.hat")
    assert g1.keys()==g2.keys()
    gene_error=max(abs(v-g2[k]) for k,v in g1.items())
    plots={}
    for case in sorted((ref/"ranks").iterdir()):
        name=case.name;args=base+["dist-genes","--genes",case/"genes.tsv","--gene-names",case/"names.tsv",
                                  "--cluster","A","--second-level","Test","--out",work/name]
        if name!="pbmc-default":args+=["--num-genes",(case/"n.txt").read_text().strip()]
        run(args,work/(name+".log"))
        own=table(work/name/"genes.tsv");gold=table(case/"reference.tsv")
        keycols=("gene","ascending_rank","descending_rank","color","label")
        same=len(own)==len(gold) and all(all(x[k]==y[k] for k in keycols) and
          abs(float(x["beta.hat"])-float(y["beta.hat"]))<1e-12 for x,y in zip(own,gold))
        marks=table(work/name/"annotations.tsv");layers=table(case/"annotations.tsv")
        labels=all(x["label"]==y["label"] and all(abs(float(x[k])-float(y[k]))<1e-12 for k in ("x","y","hjust"))
                   for x,y in zip(marks,layers)) and len(marks)==len(layers)==2
        plots[name]=dict(genes=len(own),visible_labels=sum(bool(r["label"]) for r in own),colors_and_ranks_equal=same,
                         reference_annotations_equal=labels,passed=same and labels)
    repeated=all(sha(work/"native"/n)==sha(work/"repeat"/n) for n in ("priors.tsv","results.tsv","genes.tsv"))
    passed=all(x["passed"] for x in cases.values()) and all(x["passed"] for x in plots.values()) and repeated and gene_error<1e-10
    report=dict(status="PASS" if passed else "FAIL",jar_sha256=sha(jar),source_commit="a198d22a2121474f5b0ebe53f2bd3c7d56fabb84",
        versions=(ref/"versions.txt").read_text().splitlines(),cases=cases,dist_genes=plots,
        seed_repeat_identical=repeated,gene_rows=len(g1),max_abs_gene_difference=gene_error,
        monte_carlo=dict(native_posterior=10000,native_null=100000,independent_posterior=100000,independent_null=400000),
        scope="Conditional inference from fitted PC coefficients. Measured PBMC labels are an internal expression contrast.")
    (work/"NATIVE-QUALIFICATION.json").write_text(json.dumps(report,allow_nan=False,sort_keys=True,indent=2)+"\n")
    if not passed:raise SystemExit("FAIL. Inspect NATIVE-QUALIFICATION.json")
    print(sha(work/"NATIVE-QUALIFICATION.json"))


if __name__=="__main__":
    main()
