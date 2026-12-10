"""Compare authentic MAJIQTL commands on deterministic synthetic genotypes, counts and PSI."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import numpy as np
import pysam
from scipy.stats import linregress
from runtime_fixture import prepare

def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def check(value,message):
    if not value:
        raise ValueError(message)

def table(p):
    with p.open() as f:
        return list(csv.reader(f,delimiter="\t"))

def indexed(p,rows,fmt):
    p.write_text("\n".join("\t".join(r) for r in rows)+"\n")
    gz=Path(str(p)+".gz")
    pysam.tabix_compress(str(p),str(gz))
    pysam.tabix_index(str(gz),preset=fmt)
    return gz

def main(a):
    jar=a.jar.resolve()
    source=a.source_dir.resolve()
    base=source/"src/sqtl"
    root=a.out.resolve()
    root.mkdir()
    data=root/"fixture"
    prepare(data)
    for name in ("direct","compat","package","logs"):
        (root/name).mkdir()
    check(sha(jar)==a.jar_sha256,"JAR checksum differs")
    py=sys.executable
    compat=root/"compat"
    pyc=base/"__pycache__/qtltools.cpython-39.pyc"
    gp=source/"data/example/input/gp_weight_model.pkl"
    check(sha(pyc)=="09f1b253123b8b42855719c1d026b7a9c21c63d8dc7a5ff5b79d0d2b1bbd3526" and sha(gp)=="3e054af878646eaf4b44919e972d4982375aa31c2a7ae3577591bc0e2610eb94","Wrong weighted source dependencies")
    shutil.copyfile(pyc,compat/"qtltools.pyc")
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1",PYTHONDONTWRITEBYTECODE="1")
    env.pop("PYTHONPATH",None)
    cases={}
    errors={}
    vcf=data/"genotypes.vcf.gz"
    psi=data/"psi.bed.gz"
    counts=data/"junction.bed.gz"
    total=data/"total.bed.gz"
    cov=data/"cov.tsv"

    def invoke(cmd,label,expected=0,direct=False):
        log=root/"logs"/(label+".txt")
        with log.open("w") as stream:
            proc=subprocess.run([str(c) for c in cmd],stdout=stream,stderr=subprocess.STDOUT,env=dict(env,PYTHONPATH=str(compat)) if direct else env,timeout=240)
        check(proc.returncode==expected,label+" returned "+str(proc.returncode)+"\n"+log.read_text()[-800:])
        return log

    def packaged(label,op,flags,expected=0,interpreter=py,checkout=source):
        dest=root/"package"/label
        cmd=["java","-jar",jar,"majiqtl",op,*flags,"--source-dir",checkout,"--python",interpreter,"--out",dest,"--no-config","--no-log"]
        log=invoke(cmd,"pkg-"+label,expected)
        if expected:
            check(not (dest/"associations.tsv").exists() and not (dest/"genes.tsv").exists(),label+" unexpectedly published data")
            errors[label]=dict(exit=expected,no_scientific_output=True)
        return dest

    def compare(label,files,dest,kind):
        result=table(dest/("associations.tsv" if kind=="association" else "genes.tsv"))
        expected=[]
        hashes=[]
        for i,ref in enumerate(files,1):
            raw=dest/"shards"/(f"association.{i}.tmp" if kind=="association" else f"gene.{i}.sgene.tmp")
            check(ref.read_bytes()==raw.read_bytes(),label+" genuine shard differs")
            expected.extend(x.split() for x in ref.read_text().splitlines())
            hashes.append(sha(ref))
        cols=16 if kind=="association" else 24
        check(len(result[0])==cols and expected==result[1:],label+" named export differs")
        info=dict(table(dest/"settings.tsv")[1:])
        cases[label]=dict(rows=len(expected),columns=cols,matched_samples=int(info["matched_samples"]),shards_sha256=hashes,byte_identical=True,named_fields_equal=True,nonfinite_rows=int(info["nonfinite_rows"]),nonconverged=int(info["count_nonconverged"]))
        return expected

    def associate(label,mode="psi",bed=psi,vc=vcf,window=1000,position="gene",workers=1,covariates=False):
        prefix=root/"direct"/label
        cmd=[py,base/"majiqtl_sqtl.py","--vcf",vc,"--mode",mode,"--bed",bed]
        flags=["--vcf",vc,"--mode",mode,"--bed",bed]
        if mode=="count":
            cmd.append(total)
            flags.extend(["--total-bed",total])
        cmd.extend(["--window",window,"--window_pos",position,"--chrom","chr22","-J",workers,"--out",prefix])
        flags.extend(["--window",window,"--window-pos",position,"--chrom","chr22","--threads",workers])
        if covariates:
            cmd.extend(["--cov",cov]);flags.extend(["--covariates",cov])
        invoke(cmd,"source-"+label,direct=True)
        dest=packaged(label,"associate-original",flags)
        return compare(label,[Path(str(prefix)+f".{i}.tmp") for i in range(1,workers+1)],dest,"association")

    assoc=associate("psi-gene")
    associate("count-gene",mode="count",bed=counts)
    associate("psi-covariate",covariates=True)
    associate("psi-two-workers",workers=2)
    associate("psi-ss",position="ss",window=100)
    associate("psi-empty-tss",position="tss",window=1)
    check(len(assoc)==36 and cases["psi-empty-tss"]["rows"]==0,"Expected 36 cis pairs and an authentic empty window")
    variants={r.split("\t")[2]:[g.count("1") for g in r.split("\t")[9:]] for r in (data/"genotypes.vcf").read_text().splitlines() if not r.startswith("#")}
    expressions={r[3]:list(map(float,r[6:])) for r in table(data/"psi.bed")[1:]}
    max_abs=[0.,0.,0.,0.]
    for r in assoc:
        fit=linregress(variants[r[7]],expressions[r[0]])
        refs=[fit.slope,fit.stderr,fit.slope/fit.stderr,fit.pvalue]
        obs=[float(r[i]) for i in (12,14,15,11)]
        max_abs=[max(b,abs(o-x)) for b,o,x in zip(max_abs,obs,refs)]
    check(max(max_abs)<1e-11,"Independent ordinary least squares differs "+repr(max_abs))
    variants_tsv=table(data/"genotypes.vcf")
    for r in variants_tsv:
        if not r[0].startswith("#"):
            r[9]="./."
            break
    missing=indexed(data/"missing.vcf",variants_tsv,"vcf")
    associate("psi-missing-gt",vc=missing)
    rows=table(data/"psi.bed")
    order=np.random.RandomState(1301).permutation(len(rows[0])-6)
    for row in rows[1:]:
        row[6:]=[row[6+k] for k in order]
    nullbed=indexed(data/"null.bed",rows,"bed")
    associate("psi-null",bed=nullbed)

    def weighted(label,seed):
        prefix=root/"direct"/label
        shutil.copyfile(root/"direct/psi-null.1.tmp",Path(str(prefix)+".1.tmp"))
        entry=base/"majiqtl_sgene.py"
        runner="import sys,runpy,numpy as np; from pathlib import Path; np.random.seed(int(sys.argv[1])); sys.argv=sys.argv[2:]; sys.path.insert(0,str(Path(sys.argv[0]).parent)); runpy.run_path(sys.argv[0],run_name='__main__')"
        invoke([py,"-c",runner,seed,entry,vcf,nullbed,prefix,1000,1,gp],"source-"+label,direct=True)
        opt=["--vcf",vcf,"--bed",nullbed,"--window",1000,"--seed",seed,"--association-dir",root/"package/psi-null"]
        dest=packaged(label,"sgene-original",opt)
        got=compare(label,[Path(str(prefix)+".1.sgene.tmp")],dest,"weighted")
        check(len(got)==3 and all(0<=float(x)<=1 and abs(float(x)*1000-round(float(x)*1000))<1e-9 for row in got for x in row[8:]),"Unexpected source bootstrap grid")
        return [r[8:] for r in got]

    z1=weighted("sgene-seed77",77)
    z2=weighted("sgene-seed85",85)
    check(z1!=z2 and any(0<float(x)<1 for row in z1 for x in row),"Resampling control did not respond to the choice of seed")
    basic=["--vcf",vcf,"--bed",psi,"--mode","psi"]
    sg=["--vcf",vcf,"--bed",nullbed,"--window",1000]
    packaged("count-parent","sgene-original",sg+["--association-dir",root/"package/count-gene"],2)
    packaged("window-parent","sgene-original",
        ["--vcf",vcf,"--bed",nullbed,"--window",400,"--association-dir",root/"package/psi-null"],2)
    packaged("input-parent","sgene-original",["--vcf",vcf,"--bed",psi,"--window",1000,"--association-dir",root/"package/psi-null"],2)
    packaged("unknown-chromosome","associate-original",basic+["--chrom","chrMissing"],2)
    packaged("unavailable-source","associate-original",basic,3,checkout=root/"absent")
    packaged("missing-python","associate-original",basic,3,interpreter=root/"absent-python")
    packaged("untrusted-gp","sgene-original",sg+["--association-prefix",root/"direct/psi-null","--gp-model",cov],3)
    shuffled=table(cov)
    for row in shuffled:
        row[1],row[2]=row[2],row[1]
    wrongcov=data/"swapped.tsv"
    wrongcov.write_text("\n".join("\t".join(row) for row in shuffled)+"\n")
    packaged("covariate-order","associate-original",basic+["--covariates",wrongcov],2)
    shuffled=table(data/"total.bed")
    shuffled[2][3]+="-mismatch"
    wrongbed=indexed(data/"shifted-total.bed",shuffled,"bed")
    packaged("count-grid","associate-original",["--vcf",vcf,"--bed",counts,"--mode","count","--total-bed",wrongbed],2)

    for op,filename,flags,expected in [
        ("sgene-fdr","adjusted.tsv",["--input",root/"package/sgene-seed77/genes.tsv"],48),
        ("effect-threshold","effects.tsv",["--format","count","--input",root/"package/count-gene/associations.tsv","--threshold","0.5"],36)]:
        dest=root/"package"/op
        invoke(["java","-jar",jar,"majiqtl",op,*flags,"--out",dest,"--no-config","--no-log"],"pkg-"+op)
        check(len(table(dest/filename))==expected+1,op+" unexpected row count")
    report=dict(status="PASS",jar_sha256=sha(jar),upstream_revision="624e75ac6f8a7796b4891bca5e79ae95709314c0",python=sys.version.split()[0],cases=cases,errors=errors,independent_ols_max_abs=dict(zip(["beta","se","t","p"],max_abs)),source_bootstrap_draws=1000,seed_changed_empirical_values=True,handoffs={"sgene-fdr":48,"effect-threshold":36})
    (root/"ORIGINAL-QUALIFICATION.json").write_text(json.dumps(report,indent=2)+"\n")
    print("PASS",len(cases),"source comparisons",len(errors),"expected errors")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--jar-sha256",required=True)
    p.add_argument("--source-dir",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
