#!/usr/bin/env python3
"""Compare real MosCoverY scripts against packaged normalization and cohort analysis."""
import argparse,csv,gzip,hashlib,json,math,os,shutil,subprocess
from pathlib import Path


def check(ok,msg):
    if not ok: raise ValueError(msg)


def digest(p):
    with p.open("rb") as f: return hashlib.file_digest(f,"sha256").hexdigest()


def rows(p):
    with p.open(newline="") as f: return list(csv.DictReader(f,delimiter="\t"))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ["jar","source","lib","reference","measured-regions","measured-groups","out"]:
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--source-commit",required=True)
    a=p.parse_args(); o=a.out.absolute();o.mkdir(parents=True,exist_ok=False)
    src=a.source.absolute()/"scripts";h=a.measured_regions.absolute();g=a.measured_groups.absolute()
    cli=["java","-jar",a.jar.absolute(),"moscovery"];flags=["--source-dir",src.parent,"--r-library",a.lib.absolute()]
    env=dict(os.environ,R_LIBS_USER=str(a.lib.absolute())); cases,controls={},{}
    def run(name,command,wd=o,rc=0):
        with (o/(name+".log")).open("wb") as f:
            code=subprocess.run(list(map(str,command)),cwd=wd,env=env,stdout=f,stderr=f,timeout=300).returncode
        check(code==rc,f"{name}: expected {rc}, observed {code}")
    def fixture(name,coverage,groups):
        r,gr=o/(name+".bed.gz"),o/(name+".groups.bed")
        with gzip.open(r,"wt") as f: f.write("".join("\t".join(map(str,v))+"\n" for v in coverage))
        gr.write_text("".join("\t".join(map(str,v))+"\n" for v in groups))
        return r,gr
    def normal(name,r,gr,id,expected):
        eid=str(int(id)) if id.isdigit() else "1"
        d,j=o/(name+"-direct"),o/(name+"-adapter");d.mkdir();shutil.copyfile(r,d/(eid+".regions.bed.gz"))
        run(name+"-direct",["Rscript","--vanilla",src/"4_NormalizeByGCcontentGroups.R",eid+".regions.bed.gz",gr],d)
        run(name+"-adapter",[*cli,"normalize-original",*flags,"--regions",r,"--groups",gr,"--id",id,"--out",j])
        raw=d/"out_files"/("normYcov."+eid+".txt")
        check(raw.read_bytes()==(j/raw.name).read_bytes(),name+" raw output")
        v=raw.read_text().strip().split("\t")[1]
        check(rows(j/"score.tsv")==[{"id":id,"chrY_norm":v}],name+" preserved id/score")
        check(v==expected if isinstance(expected,str) else math.isclose(float(v),expected,rel_tol=1e-13),name+" expectation")
        cases[name]=dict(operation="normalize-original",raw_source_identical=True,value=v,raw_sha256=digest(raw),regions_sha256=digest(r),groups_sha256=digest(gr))
    normal("measured-HG002-HiFi",h,g,"HG002",25/51)
    with gzip.open(h,"rt") as f:count=sum(1 for _ in f)
    check(count==101,"measured intervals");cases["measured-HG002-HiFi"]["measured_intervals"]=count
    coords=[("chr1",0,8),("chr2",2,10),("chr3",4,12),("chrY",10,20),("chrY",35,45)]
    groups=[(*v,int(v[0]=="chrY"),"b" if i in (2,4) else "a") for i,v in enumerate(coords)]
    depths=[(*v,n) for v,n in zip(coords,[10,30,50,4,30])]
    normal("subclasses",*fixture("all",depths,groups),"0007",.4)
    normal("missing-background",*fixture("orphan",depths,groups[2:]),"4","NA")
    small=[("chr1",0,1,0,1),("chrY",0,1,1,1)]
    for label,d,v in [("zero-background",3,"Inf"),("zero-over-zero",0,"NA")]:
        normal(label,*fixture(label,[("chr1",0,1,0),("chrY",0,1,d)],small),"5",v)
    normal("duplicate-join",*fixture("repeated",depths+[depths[3]],groups+[groups[0]]),"8",.4)
    normal("missing-Y",*fixture("nonY",depths[:3],groups),"9","NA")
    plain=o/"plain.bed";plain.write_bytes(gzip.decompress((o/"all.bed.gz").read_bytes()))
    normal("plain-text",plain,o/"all.groups.bed","5",.4)
    def estimate(name,values,ids=None):
        ids=ids if ids is not None else [f"S{i}" for i in range(len(values))]
        f=o/(name+".tsv");f.write_text("id\tchrY_norm\n"+"".join(f"{i}\t{v}\n" for i,v in zip(ids,values)))
        d,j=o/(name+"-direct"),o/(name+"-adapter");d.mkdir()
        run(name+"-direct",["Rscript","--vanilla",a.reference.absolute(),src/"6_mLOY_analysis.Rmd",f,d])
        run(name+"-adapter",[*cli,"estimate-original",*flags,"--scores",f,"--out",j])
        oracle,actual=rows(d/"literal.tsv"),rows(j/"estimates.tsv");check(len(oracle)==len(actual)==len(values),name+" rows")
        unequal=0
        for l,r in zip(oracle,actual):
            check(l["id"]==r["id"] and l["mLOY_bin"]==r["mLOY_bin"] and float(l["chrY_norm_scaled"])==float(r["chrY_norm_scaled"]) and float(l["mLOY_CF"])==float(r["mLOY_CF_script"]),name+" literal source output")
            truth=max(0,min(1,1-2*float(r["chrY_norm_scaled"])))
            check(abs(truth-float(r["mLOY_CF_equation"]))<1e-13,name+" paper equation")
            unequal+=abs(truth-float(r["mLOY_CF_script"]))>1e-12
        direct_threshold=(d/"threshold.txt").read_text().strip()
        actual_threshold=rows(j/"cohort.tsv")[0]["threshold"]
        if values:
            threshold=float(direct_threshold)
            check(abs(threshold-float(actual_threshold))<1e-13,name+" threshold")
        else:
            check(direct_threshold==actual_threshold=="NA" and "header-only" in (j/"WARNINGS.md").read_text(),name+" empty cohort")
            threshold=None
        if len(ids)!=len(set(ids)):
            check([r["id"] for r in actual]==ids and "Repeated sample labels" in (j/"WARNINGS.md").read_text(),name+" repeated labels")
        cases[name]=dict(operation="estimate-original",rows=len(values),literal_source_identical=True,formula_verified_all=True,
                         literal_vs_equation_differences=unequal,threshold=threshold,positive_calls=sum(int(r["mLOY_bin"]) for r in actual))
        return f
    valid=estimate("cohort-boundaries",[-.25,-.125,.25,.25,.375,.5,.5,.625,.75])
    boundary=rows(o/"cohort-boundaries-adapter/estimates.tsv")
    check(cases["cohort-boundaries"]["threshold"]==0 and boundary[0]["mLOY_bin"]=="1" and boundary[1]["mLOY_bin"]=="0","strict comparison at analytical threshold")
    cases["cohort-boundaries"]["strict_threshold_verified"]=True
    estimate("cohort-ties",[.25]*4);estimate("cohort-singleton",[.55])
    estimate("cohort-repeated-labels",[.1,.25,.3,.5],["S","S","Q","S"])
    estimate("cohort-empty",[])
    def fail(name,op,args,rc,token,opts=flags):
        j=o/(name+"-adapter");run(name,[*cli,op,*opts,*args,"--out",j],rc=rc)
        check(token.lower() in (j/"WARNINGS.md").read_text().lower() and not (j/"score.tsv").exists() and not (j/"estimates.tsv").exists(),name+" diagnostic")
        controls[name]=dict(exit=rc,notice=token,no_scientific_output=True)
    for name,content,word in [("missing-cohort-observation","X\tNA\nY\t0.5\n","missing values"),("nonnumeric-score","X\tunknown\nY\t0.2\n","Nonnumeric")]:
        f=o/(name+".tsv");f.write_text("id\tchrY_norm\n"+content)
        fail(name,"estimate-original",["--scores",f],2,word)
    fail("missing-source","estimate-original",["--scores",valid],3,"runtime_install.py",["--source-dir",o/"absent"])
    fail("missing-rscript","estimate-original",["--scores",valid,"--rscript",o/"absent-R"],3,"runtime_install.py")
    c=o/"altered"/"scripts";c.mkdir(parents=True);(c/"6_mLOY_analysis.Rmd").write_text("wrong")
    fail("wrong-edition","estimate-original",["--scores",valid],3,"checksum",["--source-dir",c.parent])
    bad=o/"malformed.bed";bad.write_text("chrY\t0\t7\n")
    fail("invalid-regions","normalize-original",["--regions",bad,"--groups",g,"--id","12"],2,"original normalization failed")
    result=dict(status="PASS",release="v1",upstream_commit="9244f6760b0a3200ad45389a65798217a05a49dc",source_commit=a.source_commit,
                jar_sha256=digest(a.jar),cases=cases,controls=controls)
    (o/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(result,indent=2)+"\n")
    print("PASS",len(cases),len(controls))


if __name__=="__main__":
    main()
