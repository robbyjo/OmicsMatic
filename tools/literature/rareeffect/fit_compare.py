"""Qualify the packaged prepared-gene fit against individual archived R analyses."""
import argparse, csv, hashlib, json, math, subprocess
from collections import Counter, defaultdict
from pathlib import Path

def digest(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()

def rows(path):
    with Path(path).open() as f:
        return list(csv.DictReader(f, delimiter="\t"))

def annotation(case, out):
    info = {}
    with Path(case["bim"]).open() as f:
        for line in f:
            chrom,marker,cm,pos,alt,ref = line.split()
            info[marker] = (pos,ref,alt)
    with out.open("w") as f:
        writer = csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow("variant annotation flipped POS Allele1 Allele2".split())
        for v in rows(case["variants"]):
            writer.writerow([v["variant"],v["annotation"],v["flipped"],*info.get(v["variant"],("NA","NA","NA"))])

def compare(case, jar, dest, component_dir):
    work = dest/case["name"]
    work.mkdir()
    variant = work/"annotation.tsv"
    annotation(case,variant)
    fit=work/"fit"
    args=["java","-jar",str(jar),"rareeffect","fit","--genotypes",case["genotypes"],"--variants",str(variant),
          "--null",case["null"],"--trait",case["trait"],"--gene",case["gene"],"--chrom",case["chrom"],
          "--adaptive-ridge",str(case["ridge"]).lower(),"--out",str(fit)]
    with (work/"log").open("w") as f:
        subprocess.run(args,stdout=f,stderr=subprocess.STDOUT,check=True)
    native=rows(fit/"effects.tsv"); source=rows(case["source_prefix"]+"_effect.txt")
    maxima,relative=defaultdict(float),defaultdict(float)
    checks=Counter(); failures=[]
    def numeric(field,a,b):
        if a=="NA" or b=="NA":
            assert a==b,(field,a,b)
            checks["matching_NA"]+=1
            return
        a,b=float(a),float(b)
        assert math.isfinite(a) and math.isfinite(b)
        d=abs(a-b); maxima[field]=max(maxima[field],d)
        if b:relative[field]=max(relative[field],d/abs(b))
        checks["numeric"]+=1
        if not math.isclose(a,b,rel_tol=2e-4,abs_tol=2e-7):
            failures.append(dict(field=field,native=a,original=b))
    for a,b,num,idcol in [(native,source,{"AC_Allele2","AF_Allele2","BETA","SE"},"MarkerID"),
                            (rows(fit/"heritability.tsv"),rows(case["source_prefix"]+"_h2.txt"),
                             {"h2","h2_signed","tau_adj","n_variants"},"group")]:
        assert [r[idcol] for r in a]==[r[idcol] for r in b],case["name"]
        for left,right in zip(a,b):
            for key in right:
                if key in num: numeric(key,left[key],right[key])
                else:
                    assert left[key]==right[key],(key,left[key],right[key])
                    checks["labels"]+=1
    class_source=Path(component_dir)/(case["name"]+".tsv")
    original_components=rows(class_source)
    java_components=rows(fit/"components.tsv")
    assert [r["group"] for r in java_components]==[r["group"] for r in original_components]
    for a,b in zip(java_components,original_components):
        for field in b:
            if field!="group":numeric("component."+field,a[field],b[field])
    for a,b in zip(native,source):numeric("PEV_from_SE",a["PEV"],float(b["SE"])**2)
    if case.get("unrounded"):
        unrounded={r["variant"]:r for r in rows(case["unrounded"])}
        for a in native:numeric("unrounded_PEV",a["PEV"],unrounded[a["MarkerID"]]["PEV"])
    return dict(name=case["name"],trait=case["trait"],gene=case["gene"],adaptive_ridge=case["ridge"],
                samples=len(rows(case["null"])),variants=len(native),annotations=len({r["annotation"] for r in native}),
                firth_replacements=sum(r["firth_applied"]=="true" for r in native),flipped=sum(r["flipped"]=="true" for r in native),
                checks=dict(checks),max_abs=dict(maxima),max_relative=dict(relative),out_of_tolerance=failures,
                source_components_sha256=digest(class_source),source_effect_sha256=digest(case["source_prefix"]+"_effect.txt"),source_h2_sha256=digest(case["source_prefix"]+"_h2.txt"),
                native_effect_sha256=digest(fit/"effects.tsv"),native_h2_sha256=digest(fit/"heritability.tsv"),
                genotypes_sha256=digest(case["genotypes"]),variants_sha256=digest(variant),null_sha256=digest(case["null"]))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","manifest","components","out"):p.add_argument("--"+name,required=True,type=Path)
    opt=p.parse_args();opt.out.mkdir()
    results=[compare(c,opt.jar,opt.out,opt.components) for c in json.loads(opt.manifest.read_text())]
    failed=sum(len(c["out_of_tolerance"]) for c in results)
    receipt=dict(status="DIFFERENCES" if failed else "PASS",jar_sha256=digest(opt.jar),
                 source_commit="365deeff9149fc2b5a66da8fa3799637bcb30af3",absolute_tolerance=2e-7,relative_tolerance=2e-4,cases=results)
    (opt.out/"FIT-COMPARISON.json").write_text(json.dumps(receipt,indent=2)+"\n")
    print(json.dumps(dict(cases=len(results),discrepancies=failed,max_beta_delta=max(c["max_abs"]["BETA"] for c in results))))
    raise SystemExit(1 if failed else 0)
if __name__=="__main__":main()
