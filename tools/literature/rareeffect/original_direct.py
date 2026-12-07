"""Compare unmodified v1.5.2 CLI vs the packaged operations, including real SAIGE models."""
import argparse,collections,concurrent.futures,csv,hashlib,json,math,os,subprocess
from pathlib import Path
RUNTIME=Path.home()/".local/opt/omicsmatic/rareeffect/1.5.2"
ENV=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",MKL_NUM_THREADS="1")
def sha(p):
    with p.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def table(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def command(args,log,expected=0):
    with log.open("wb") as stream:run=subprocess.run([str(x) for x in args],env=ENV,stdout=stream,stderr=subprocess.STDOUT)
    if run.returncode!=expected:raise RuntimeError(f"{log}: expected {expected}, got {run.returncode}; {log.read_text()[-950:]}")
def specifications(r):
    s=r/"source/SAIGE-main/extdata";b=s/"input/nfam_100_nindep_0_step1_includeMoreRareVariants_poly";cases=[]
    for trait in ("quantitative","binary"):
        null=s/"output"/("example_"+trait+".rda")
        cases.append(("official-"+trait,"GENE1","1",trait,b,s/"input/group_new_snpid.txt",null,10,False,False,False,False))
        cases.append(("three-"+trait,"THREE","1",trait,r/"fixtures/orientation",r/"fixtures/THREE.group",null,1,False,False,False,False))
        cases.append(("threeflip-"+trait,"THREE","1",trait,r/"fixtures/orientation-flip",r/"fixtures/THREE.group",null,1,False,False,False,False))
        cases.append(("pooled-"+trait,"THREE","1",trait,r/"fixtures/orientation",r/"fixtures/THREE.group",null,3,True,True,True,False))
        if trait=="quantitative":cases.append(("three-ridge","THREE","1",trait,r/"fixtures/orientation",r/"fixtures/THREE.group",null,1,False,False,False,True))
        name="binary" if trait=="binary" else "expression";m=r/"measured"/name
        cases.append(("human-"+name,"LDLR","19",trait,m/"locus",m/"LDLR.group",m/"model.rda",10,False,False,False,False))
    return cases
def run_case(spec,r,jar):
    name,gene,chrom,trait,b,gr,null,mac,lof,mis,syn,ar=spec
    raw=r/"direct"/name;raw.mkdir(exist_ok=True,parents=True)
    pkg=r/("packaged-"+sha(jar)[:12]) if jar else None
    if pkg:pkg.mkdir(exist_ok=True)
    args=["--"+key+"File="+str(b)+"."+key for key in ("bed","bim","fam")]+["--groupFile="+str(gr),"--geneName="+gene]
    direct=[RUNTIME/"bin/Rscript","--vanilla"];base=RUNTIME/"extdata";pre=raw/"result"
    fit=[*direct,base/"run_RareEffect.R",*args,"--outputPrefix="+str(pre),"--traitType="+trait,"--chrom="+chrom,"--rdaFile="+str(null),"--macThreshold="+str(mac)]
    for k,v in zip(("collapseLoF","collapsemis","collapsesyn","apply_AR"),(lof,mis,syn,ar)):fit.append("--"+k+"="+str(v).upper())
    command(fit,raw/"direct-fit.log")
    eff=raw/"result_effect.txt";h2=raw/"result_h2.txt";assert len(table(eff))>=1 and len(table(h2))==4
    exclude=r/"fixtures/exclude.txt" if name=="three-ridge" else None
    score=[*direct,base/"calculate_RareEffect_PRS.R",*args,"--effectFile="+str(eff),"--outputPrefix="+str(pre)]
    if exclude:score.append("--commonVariantsToExclude="+str(exclude))
    command(score,raw/"direct-score.log")
    scorefile=raw/("result_"+gene+"_score.txt")
    scores=table(scorefile);rows=table(eff)
    rec=dict(case=name,trait=trait,genotype_samples=len(b.with_suffix(".fam").read_text().splitlines()),effects=len(rows),groups=len(table(h2)),scores=len(scores),nonzero_scores=sum(float(x["PRS"])!=0 for x in scores),pooled_effects=sum(x["is_UR"]=="TRUE" for x in rows),finite_effect_se=sum(math.isfinite(float(x["SE"])) for x in rows if x["SE"]!="NA"),direct_bytes={f.name:sha(f) for f in (eff,h2,scorefile)})
    if not jar:return rec
    tag=["java","-jar",jar,"rareeffect"];a=["--bfile",b,"--groups",gr,"--gene",gene]
    pf=pkg/(name+"-fit");ps=pkg/(name+"-score")
    if not pf.exists():
        f=[*tag,"original",*a,"--chrom",chrom,"--trait",trait,"--null-model",null,"--mac-threshold",str(mac),"--out",pf]
        for k,v in zip(("collapse-lof","collapse-mis","collapse-syn","adaptive-ridge"),(lof,mis,syn,ar)):f.extend(["--"+k,str(v).lower()])
        command(f,pkg/(name+"-fit.log"))
    if not ps.exists():
        sc=[*tag,"original-score",*a,"--effects",pf/"original"/eff.name,"--out",ps]
        if exclude:sc.extend(["--exclude-variants",exclude])
        command(sc,pkg/(name+"-score.log"))
    for f,target in [(eff,pf),(h2,pf),(scorefile,ps)]:assert f.read_bytes()==(target/"original"/f.name).read_bytes(),(name,f.name)
    pev=table(pf/"original/prediction-error-variance.tsv");assert len(pev)==len(rows)
    for a,b in zip(rows,pev):
        assert a["MarkerID"]==b["MarkerID"]
        if a["SE"]!="NA":assert math.isclose(float(b["PEV_from_reported_SE"]),float(a["SE"])**2,rel_tol=2e-14,abs_tol=1e-16)
    rec.update(byte_identical_products=3,PEV_rows=len(pev),status="PASS")
    return rec
def main():
    a=argparse.ArgumentParser();a.add_argument("root",type=Path);a.add_argument("--jar",type=Path);a.add_argument("--jobs",type=int,default=3);args=a.parse_args();r=args.root.resolve();jar=args.jar.resolve() if args.jar else None
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as ex:
        rows=list(ex.map(lambda s:run_case(s,r,jar),specifications(r)))
    receipt=dict(status="PASS",archived_source_commit="365deeff9149fc2b5a66da8fa3799637bcb30af3",jar_sha256=sha(jar) if jar else None,cases=rows,paired_operations=2*len(rows) if jar else 0,total_by_product={k:sum(x[k] for x in rows) for k in ("effects","groups","scores")})
    (r/("ORIGINAL-COMPARISON.json" if jar else "direct-controls.json")).write_text(json.dumps(receipt,indent=2)+"\n")
if __name__=="__main__":main()
