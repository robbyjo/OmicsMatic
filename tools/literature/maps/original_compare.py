"""Compare all ordered original and packaged MAPS output fields, without exporting contact records."""
import argparse
import collections
import hashlib
import json
import math
from pathlib import Path
import subprocess
from concurrent.futures import ThreadPoolExecutor

SET = "test_set1.10k"
PEAK = SET + ".2.peaks"
BED = SET + ".2.sig3Dinteractions.bedpe"
SUM = "summary." + SET + ".txt"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def table(path):
    with path.open() as f:
        h = f.readline().rstrip("\r\n")
        tab = "\t" in h
        split = (lambda s:s.rstrip("\r\n").split("\t")) if tab else str.split
        header, rows = split(h), [split(line) for line in f if line.strip()]
    if rows and len(rows[0]) == len(header)+1:
        header = [""]+header  # original R writes row names without an extra header field
    if any(len(row)!=len(header) for row in rows):
        raise ValueError("Ragged original or packaged table: " + path.name)
    return header, rows


def compare(p, q, required=True):
    names, a = table(p)
    bnames, b = table(q)
    if names!=bnames or len(a)!=len(b):
        raise ValueError(f"Shape/header {p.name}: {len(a)}, {len(b)}; {names} vs {bnames}")
    errors = collections.Counter()
    deltas = collections.Counter()
    for x,y in zip(a,b):
        for name,v,w in zip(names,x,y):
            if v==w:
                continue
            try:
                u, z = float(v), float(w)
            except ValueError:
                errors[name] += 1
                continue
            # Do not hide a relative error in very small p/q-values.
            tolerance = 0 if name in ("p_val", "p_val_reg2", "p_bonferroni", "fdr", "AND_max_pval", "AND_max_fdr", "XOR_max_pval", "XOR_max_fdr", "max_pval", "max_fdr") else 1e-12
            if not math.isclose(u,z,abs_tol=tolerance,rel_tol=1e-10) and not (math.isnan(u) and math.isnan(z)):
                errors[name]+=1
            if math.isfinite(u) and math.isfinite(z):
                deltas[name]=max(deltas[name],abs(u-z))
    r=dict(rows=len(a),columns=len(names),out_of_tolerance_by_column=dict(errors),max_abs_difference_by_column=dict(deltas),
           ordered_rows_checked=True,byte_identical=digest(p)==digest(q))
    if errors and required:
        raise ValueError("Ordered values differ in "+p.name+": "+str(r))
    return r


def tableset(a,b,names,required=True):
    res=[compare(a/n,b/n,required) for n in names]
    return dict(files=len(res),rows=sum(r["rows"] for r in res),table_comparisons=res)


def run(jar, work, label, mode, options, code=0):
    out=work/label
    cmd=["java","-jar",str(jar),"maps",mode,*map(str,options),"--out",str(out)]
    with (work/(label+".log")).open("xb") as f:
        rc=subprocess.run(cmd,stdout=f,stderr=subprocess.STDOUT).returncode
    if rc!=code:
        raise ValueError(f"{label} expected exit {code}, found {rc}")
    return out


def model(jar,refs,orig,work,name,model,n,x,rscript,filtered=False):
    direct=orig/name
    options=["--reg-dir",refs/"published","--dataset",SET,"--bin-size",10000,"--autosomes",n,
             "--sex-chroms","X" if x else "none","--rscript",rscript]
    if filtered:
        options+=["--filter",direct/"filter.tsv"]
    else:
        options+=["--model",model]
    adapt=run(jar,work,name+"-adapter","fit-call-original",options)
    native=run(jar,work,name+"-native","call-peaks",["--fits",adapt/"fits.tsv","--bin-size",10000])
    expected=sorted(p.name for p in direct.glob("*.MAPS2_"+model))
    if len(expected)!=2*(n+x):
        raise ValueError("Incomplete original fit output")
    a=tableset(direct,adapt,expected)
    res=dict(fits=a,adapter={},native={},format={})
    for source, target, key in [(PEAK,"peaks.tsv","peaks"),(BED,"sig3Dinteractions.bedpe","bedpe"),(SUM,"summary.tsv","summary")]:
        res["adapter"][key]=compare(direct/source,adapt/source)
        res["native"][key]=compare(direct/source,native/target)
    for op in ["format-peaks-original","format-peaks"]:
        options=["--peaks",direct/PEAK,"--bin-size",10000]
        if op.endswith("original"):
            options+=["--rscript",rscript]
        out=run(jar,work,name+"-"+op,op,options)
        res["format"][op]=compare(direct/BED,out/"sig3Dinteractions.bedpe")
    return res


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for v in ("refs","direct","work","jar","out"):
        p.add_argument("--"+v,type=Path,required=True)
    p.add_argument("--python",required=True)
    p.add_argument("--rscript",default="/usr/bin/Rscript")
    args=p.parse_args()
    refs,orig,w,jar=[getattr(args,v).resolve() for v in ("refs","direct","work","jar")]
    w.mkdir()
    expected=sorted(f.name for f in (refs/"published").glob("reg_raw.*") if f.suffix in (".and",".xor"))
    opts=["--dataset","test_set1","--bin-size",10000,"--range",1000000,"--autosomes",19,"--sex-chroms","X",
          "--peaks",refs/"input/peaks.narrowPeak","--features",refs/"input/features.tsv","--long-dir",refs/"input/contacts","--short-dir",refs/"input/contacts"]
    prep={}
    for key,op in [("adapter","prepare-original"),("native","prepare")]:
        out=run(jar,w,key,op,opts+(["--python",args.python] if key=="adapter" else []))
        prep[key]=tableset(orig/"prepare",out,expected)
        prep[key]["qc_byte_identical"]=digest(orig/"prepare/test_set1.maps.qc")==digest(out/"test_set1.maps.qc")
        if not prep[key]["qc_byte_identical"]:raise ValueError("Preparation QC differs")
    prep["historical"]=tableset(refs/"published",orig/"prepare",expected,False)
    md={}
    with ThreadPoolExecutor(max_workers=2) as ex:
        futures={}
        for name,m,n,x,f in [("pospoisson","pospoisson",19,True,False),("negbinom-chr1-5","negbinom",5,False,False),("filtered-autosomes","pospoisson",19,False,True)]:
            futures[name]=ex.submit(model,jar,refs,orig,w,name,m,n,x,args.rscript,f)
        md={name:v.result() for name,v in futures.items()}
    diag={}
    for key,options,orig_code,txt in [("full_negbinom",["--model","negbinom"],1,"theta.ml"),("filter_with_X",["--filter",orig/"filtered/filter.tsv"],1,"character string or connection")]:
        dest=run(jar,w,key,"fit-call-original",["--reg-dir",refs/"published","--dataset",SET,"--bin-size",10000,"--autosomes",19,"--sex-chroms","X","--rscript",args.rscript,*options],2)
        msg=(dest/"WARNINGS.md").read_text()
        log=(dest/"fit.stderr").read_text()
        if "FAIL2" not in msg or txt not in log or list(dest.glob("*.bedpe")):raise ValueError("Original failure mismatch")
        diag[key]=dict(upstream_exit=orig_code,packaged_exit=2,prominent_warning=True,upstream_diagnostic=txt)
    pub=refs/"published"
    current=orig/"pospoisson"
    hist={n:compare(pub/n,current/n,False) for n in (PEAK,BED,SUM)}
    hist["fits"]=tableset(pub,current,sorted(p.name for p in pub.glob("*.MAPS2_pospoisson")),False)
    early=next((refs/"historical").glob("*.bedpe"))
    def anchors(path):
        names,rows=table(path)
        return {tuple(row[:6]) for row in rows}
    aa,bb=anchors(early),anchors(pub/BED)
    hist["earlier_bedpe"]=dict(earlier=len(aa),later=len(bb),shared_anchors=len(aa&bb),earlier_only=len(aa-bb),later_only=len(bb-aa))
    receipt=dict(status="PASS",jar_sha256=digest(jar),preparation=prep,models=md,diagnostics=diag,historical=hist,
                 tolerance="Numeric absolute 1e-12 plus relative 1e-10; probabilities relative 1e-10 without absolute floor; exact strings, header, row order.")
    with args.out.open("x") as f:
        json.dump(receipt,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
