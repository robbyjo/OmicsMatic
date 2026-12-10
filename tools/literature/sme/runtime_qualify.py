#!/usr/bin/env python3
"""Verify unmodified sme 0.0.1 and smer 0.0.3 against the normal packaged entry point."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import h5py
import numpy as np


def run(cmd, env, log):
    with log.open("w") as stream:
        return subprocess.run(cmd,env=env,stdout=stream,stderr=subprocess.STDOUT,check=False).returncode


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def read(path,keys):
    with path.open() as stream:
        rows=list(csv.DictReader(stream,delimiter="\t"))
    result={tuple(row[k] for k in keys):row for row in rows}
    assert len(rows)==len(result)
    return result


def compare(left,right):
    errors={}
    for file,keys,fields in [("results.tsv",("id","index","chromosome","position"),("p","pve","vc","se")),
                            ("components.tsv",("id","component"),("vc","se","pve","p"))]:
        a=read(left/file,keys)
        b=read(right/file,keys)
        assert a.keys()==b.keys()
        totals={}
        for f in fields:
            diffs=[]
            for i in a:
                x=float("nan") if a[i][f] in ("NA","NaN") else float(a[i][f])
                y=float("nan") if b[i][f] in ("NA","NaN") else float(b[i][f])
                if math.isfinite(x) and math.isfinite(y):
                    assert math.isclose(x,y,abs_tol=2e-10,rel_tol=2e-10),(file,i,f,x,y)
                    diffs.append(abs(x-y))
                else:
                    assert (math.isnan(x) and math.isnan(y)) or x==y
            totals[f]={"finite":len(diffs),"max_abs":max(diffs,default=0.)}
        errors[file]={"rows":len(a),"fields":totals}
    return errors


def main():
    p=argparse.ArgumentParser()
    for name in ("jar","lib001","lib003","deps","mvmapit","testdata","generated-mask","work","out"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    work=a.work.resolve()
    work.mkdir(exist_ok=False)
    assert not a.out.exists()
    resource.setrlimit(resource.RLIMIT_CORE,(0,resource.getrlimit(resource.RLIMIT_CORE)[1]))
    package=a.testdata.resolve()
    prefix=package/"test_2"
    bim=[r.split()[1] for r in Path(str(prefix)+".bim").read_text().splitlines()]
    fam=[r.split()[:2] for r in Path(str(prefix)+".fam").read_text().splitlines()]
    assert len(fam)==len(bim)==200 and len(set(bim))==200
    focal=[2,8,44,89,131,178]
    (work/"focal.txt").write_text("".join(bim[i-1]+"\n" for i in reversed(focal)))
    pairs=[(f,i,"NA" if n==3 else "-9" if n==6 else "0" if n==12 else
            format(math.sin(n*0.371)+0.25*math.cos(n*0.19),".17g")) for n,(f,i) in enumerate(fam,1)]
    (work/"direct.pheno").write_text("FID IID trait\n"+"".join(" ".join(v)+"\n" for v in pairs))
    (work/"permuted.pheno").write_text("FID IID other trait\n"+"".join(f"{f} {i} 5 {y}\n" for f,i,y in reversed(pairs)))
    for filename,gxg,ld in [("include.h5",True,False),("ld.h5",False,True),("both.h5",True,True)]:
        with h5py.File(work/filename,"w") as h:
            for index in focal:
                j=index-1
                if gxg:
                    h[f"annotation/{j}"]=np.array(sorted({j,*range(2,197,3),9999}),dtype="int32")
                if ld:
                    h[f"blocks/{j}"]=np.array([j,(j+1)%200],dtype="int32")
    with h5py.File(work/"empty.h5","w") as h:
        for index in focal:
            h[f"annotation/{index-1}"]=np.array([],dtype="int32")
    alias_prefix=work/"ambiguous-panel"
    for suffix in (".bed",".bim"):
        os.link(Path(str(prefix)+suffix),Path(str(alias_prefix)+suffix))
    fam_lines=Path(str(prefix)+".fam").read_text().splitlines()
    fields=fam_lines[1].split()
    fields[0]="1.0"
    fam_lines[1]=" ".join(fields)
    Path(str(alias_prefix)+".fam").write_text("\n".join(fam_lines)+"\n")
    alias_y=work/"ambiguous.pheno"
    alias_y.write_text("FID IID trait\n"+"".join(f"{'1.00' if k==1 else f} {i} {y}\n" for k,(f,i,y) in enumerate(pairs)))
    parent=[1,4,5,50,51,92,100]
    (work/"parent.txt").write_text("".join(f"rs{i}\n" for i in parent))
    group=np.array([*range(30),*range(60,90)],dtype="int32")
    usable=[]
    with h5py.File(work/"independent.h5","w") as truth,h5py.File(a.generated_mask,"r") as actual:
        for index in parent:
            j=index-1
            excluded=next((list(r) for r in (range(4),range(4,9),range(85,92)) if j in r),[j])
            truth[f"gxg/{j}"]=group
            truth[f"ld/{j}"]=np.array(excluded,dtype="int32")
            assert set(actual[f"gxg/{j}"][:])==set(group)
            assert set(actual[f"ld/{j}"][:])==set(excluded)
            usable.append(len(set(group)-set(excluded)-{j}))
    assert usable==[56,56,55,60,60,55,60]
    cases=[("unmasked","",123,3),("different-seed","",124,3),("one-at-time","",123,1),
           ("include","include.h5",123,3),("ld-only","ld.h5",123,3),("both","both.h5",123,3),
           ("p242-mask","generated",123,3),("no-partners","empty.h5",123,3)]
    oracle=Path(__file__).with_name("runtime_reference.R").resolve()
    res={"status":"PASS","jar_sha256":digest(a.jar),"reference_driver_sha256":digest(oracle),"secondary_panel":{"samples":200,"background":200,"focal":focal,"trait":"deterministic sine/cosine control with two missing observations and one observed zero"},"generated_p242_mask":{"bim_focals":parent,"usable_partners":usable,"sha256":digest(a.generated_mask),"independently_checked_members":True},"versions":{}}
    for version,lib in [("0.0.1",a.lib001),("0.0.3",a.lib003)]:
        env=dict(os.environ,R_LIBS=os.pathsep.join(str(x.resolve()) for x in (a.deps,a.mvmapit)),
                 R_LIBS_USER=str(lib.resolve()),OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
        base=work/version
        base.mkdir()
        details={}
        res["versions"][version]={"cases":details}
        for name,mask,seed,chunk in cases:
            is_parent=name=="p242-mask"
            pre=(package/"test") if is_parent else prefix
            pheno=package/"test_h2_0.5.pheno" if is_parent else work/"direct.pheno"
            mapped=pheno if is_parent else work/"permuted.pheno"
            source_mask=str(work/"independent.h5") if is_parent else str(work/mask) if mask else ""
            actor_mask=str(a.generated_mask.resolve()) if is_parent else source_mask
            include,exclude=("gxg","ld") if is_parent else ("annotation","blocks")
            indices=parent if is_parent else focal
            source=base/("direct-"+name)
            dest=base/("packaged-"+name)
            source.mkdir()
            args=["Rscript","--vanilla",str(oracle),version,str(pre),str(pheno),source_mask,",".join(map(str,indices)),
                  "10","10",str(seed),str(chunk),include,exclude,str(source)]
            assert run(args,env,base/(name+"-direct.log"))==0,name
            cli=["java","-jar",str(a.jar.resolve()),"sme","fit-original","--bfile",str(pre),"--phenotypes",str(mapped),
                 "--sample-key","fid" if is_parent else "fid-iid","--variants",str(work/("parent.txt" if is_parent else "focal.txt")),
                 "--trait","pheno" if is_parent else "trait","--seed",str(seed),"--chunk-size",str(chunk),
                 "--random-vectors","10","--blocks","10","--threads","1","--version",version,"--r-library",str(lib.resolve()),"--out",str(dest)]
            if actor_mask:
                cli+=["--mask",actor_mask,"--gxg-group",include,"--ld-group",exclude]
            assert run(cli,env,base/(name+"-packaged.log"))==0,name
            comparison=compare(source,dest)
            expected_finite=0 if name=="no-partners" else len(indices)
            assert comparison["results.tsv"]["fields"]["p"]["finite"]==expected_finite,(name,comparison)
            if name=="no-partners":
                assert "without interaction partners" in (dest/"WARNINGS.md").read_text()
                assert "undefined" in (dest/"WARNINGS.md").read_text()
            details[name]={"seed":seed,"compared":comparison,"results_sha256":digest(dest/"results.tsv")}
            if is_parent:
                masks=read(dest/"mask-counts.tsv",("index",))
                assert [int(masks[(str(i),)]["usable_partners"]) for i in indices]==usable
            if name=="both":
                assert "out-of-range" in (dest/"WARNINGS.md").read_text()
        assert details["unmasked"]["results_sha256"]!=details["different-seed"]["results_sha256"]
        repeat=compare(base/"packaged-unmasked",base/"packaged-one-at-time")
        res["versions"][version]["fixed_seed_chunk_parity"]=repeat["results.tsv"]["fields"]["p"]
        res["versions"][version]["distinct_seeds_changed_fit"]=True
        cmd=["java","-jar",str(a.jar.resolve()),"sme","fit-original","--bfile",str(prefix),"--phenotypes",
             str(work/"permuted.pheno"),"--trait","trait","--blocks","10","--seed","123","--variants",str(work/"focal.txt")]
        failures={}
        for label,rc,extra in [("missing-runtime",3,["--r-library",str(work/"absent")]),
                        ("wrong-release",3,["--r-library",str(lib),"--version","0.0.3" if version=="0.0.1" else "0.0.1"]),
                        ("unknown-mask-groups",2,["--mask",str(work/"both.h5")]),
                        ("absent-focal-dataset",2,["--mask",str(a.generated_mask),"--r-library",str(lib)])]:
            dst=base/label
            observed=run(cmd+extra+["--out",str(dst)],env,base/(label+".log"))
            assert observed==rc and (dst/"WARNINGS.md").is_file() and not (dst/"results.tsv").exists(),(label,observed)
            failures[label]=rc
        ambiguous=base/"ambiguous-family-alias"
        alias_cmd=["java","-jar",str(a.jar.resolve()),"sme","fit-original","--bfile",str(alias_prefix),
                   "--phenotypes",str(alias_y),"--sample-key","fid","--blocks","10","--seed","123",
                   "--r-library",str(lib.resolve()),"--version",version,"--out",str(ambiguous)]
        assert run(alias_cmd,env,base/"ambiguous.log")==2
        assert "ambiguous" in (ambiguous/"WARNINGS.md").read_text().lower() and not (ambiguous/"results.tsv").exists()
        failures["ambiguous-family-alias"]=2
        res["versions"][version]["recovery"]=failures
        print(version,"PASS",flush=True)
    a.out.write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
