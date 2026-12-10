"""Check final TEMR selection and fitting on measured ancestry-stratified GWAS rows."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

def read(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
def sha(path):
    with path.open("rb") as f:return hashlib.file_digest(f,"sha256").hexdigest()
def invoke(cmd, log):
    with log.open("x") as f:
        subprocess.run(cmd,check=True,stdout=f,stderr=subprocess.STDOUT)

def selection(args, target, window):
    name=f"sel-{target}-{window}"
    dest=args.out/name
    old=args.stage/name/"java"
    cmd=["java","-Xmx2g","-jar",str(args.jar),"temr","select-instruments","--associations",str(args.stage/"ld/selection.tsv"),
         "--populations","EAS,AFR,AMR,EUR","--target",target,"--bfile",str(args.stage/"ld"/target),
         "--window-kb",str(window),"--build","GRCh37","--scale","neglog10","--out",str(dest)]
    invoke(cmd,args.out/(name+".log"))
    outputs={}
    for file in ("ranking.tsv","instruments.tsv","exclusions.tsv"):
        outputs[file]=sha(dest/file)
        if outputs[file]!=sha(old/file):raise ValueError(name+" changed "+file)
    independent=read(args.stage/"founder-qc"/(target+"-"+str(window)+"-founders.tsv"))
    observed=read(dest/"reference-qc.tsv")
    refs={r["snp"]:r for r in independent}
    if len(refs)!=len(observed) or set(refs)!={r["snp"] for r in observed}:raise ValueError("Founder keys")
    mono=0
    for r in observed:
        ref=refs[r["snp"]]
        for orig,key in [("called","called_founders"),("missing","missing_founders"),
                         ("a1_chromosomes","allele1_count"),("a2_chromosomes","allele2_count")]:
            if int(r[key])!=int(ref[orig]):raise ValueError("BED founder count: "+r["snp"])
        if min(int(ref["a1_chromosomes"]),int(ref["a2_chromosomes"]))==0:mono+=1
    if mono and not (dest/"WARNINGS.md").is_file():raise ValueError("Missing reference warning")
    return {"panel":target,"window_kb":window,"retained":len(refs),"monomorphic":mono,"full_founder_counts_equal":True,
            "unchanged_selection_files":outputs,"qc_sha256":sha(dest/"reference-qc.tsv")}

def fit(args, name):
    source=args.stage/name
    dest=args.out/name
    dest.mkdir()
    result={"panel":name,"input_sha256":sha(source/"harmonized.tsv")}
    reference={r["population"]:r for r in read(source/"paper-reference.tsv")}
    modes=["paper","package-0.1.0"]
    if name.startswith("polymorphic-"):modes.append("original")
    for mode in modes:
        operation="fit-original" if mode=="original" else "fit"
        cmd=["java","-Xmx1g","-jar",str(args.jar),"temr",operation,"--instruments",str(source/"harmonized.tsv"),
             "--populations","EAS,AFR,AMR,EUR","--out",str(dest/mode)]
        if mode=="original":
            cmd+=["--rscript",str(args.rscript),"--library",str(args.library),"--method","CG","--timeout-seconds","1200"]
        else:cmd+=["--convention",mode]
        invoke(cmd,dest/(mode+".log"))
        rows=read(dest/mode/"temr.tsv")
        if len(rows)!=3 or set(r["population"] for r in rows)!=set(reference):raise ValueError("Target set "+name)
        if mode=="paper":
            fields=("beta","se","lr_chisq","p_value","log_p")
            errors={k:0. for k in fields}
            recovered=[]
            old={r["population"]:r for r in read(source/mode/"temr.tsv")}
            for row in rows:
                pop=row["population"]
                if row["status"]!="OK":raise ValueError("Paper fit failed: "+str(row))
                if old[pop]["status"]!="OK":recovered.append(pop)
                for k in fields:
                    v=float(row[k]); expected=float(reference[pop][k])
                    if not math.isfinite(v) or abs(v-expected)>1e-8*max(1,abs(expected)):
                        raise ValueError(f"R mismatch: {name}, {pop}, {k}: {v}, {expected}")
                    errors[k]=max(errors[k],abs(v-expected))
            result["paper_absolute_discrepancies"]=errors
            result["previously_unresolved_now_matching_R"]=recovered
        else:
            products=["temr.tsv","population-estimates.tsv"]
            if mode=="original":products.append("original.rds")
            for f in products:
                if sha(dest/mode/f)!=sha(source/mode/f):raise ValueError(f"Changed {name}/{mode}/{f}")
            result[mode+"_identical_products"]=products
    return result

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for k in ["stage","jar","rscript","library","out"]:ap.add_argument(k,type=Path)
    a=ap.parse_args()
    a.out.mkdir()
    targets=("EAS","AFR","AMR")
    panels=[f"fit-{k}-{w}" for k in targets for w in (10000,250)]+["polymorphic-"+k for k in targets]
    with ThreadPoolExecutor(3) as ex:
        comparisons=list(ex.map(lambda x: selection(a,*x),[(k,w) for k in targets for w in (10000,250)]))
        fits=list(ex.map(lambda n: fit(a,n),panels))
    receipt={"status":"PASS","jar_sha256":sha(a.jar),"selections":comparisons,"fits":fits}
    (a.out/"verification.json").write_text(json.dumps(receipt,indent=2)+"\n")

if __name__=="__main__":main()
