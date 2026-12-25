# SPDX-License-Identifier: GPL-3.0-or-later
"""Run source comparisons for the P128 operations using synthetic data."""
from pathlib import Path
import argparse
import csv
import hashlib
import json
import math
import subprocess

HERE = Path(__file__).resolve().parent


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(path):
    with path.open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream,delimiter="\t"))


def run(args, folder, code=0):
    p = subprocess.run(args,cwd=folder,capture_output=True,text=True,errors='replace')
    require(p.returncode==code,(p.returncode,p.stdout[-500:],p.stderr[-1500:]))
    if p.stderr:
        print(p.stderr.strip())


def compare(actual, reference, numeric, stats, tag, tol, ignore=()):
    require(len(reference)>0 and len(actual)==len(reference), (tag,len(actual),len(reference)))
    errors = {}
    for i,(a,b) in enumerate(zip(actual,reference),1):
        require(set(a)==set(b) and set(numeric)<=set(a),(tag,a.keys(),b.keys()))
        for k in b:
            if k in ignore:
                continue
            if k in numeric and b[k]!='NA':
                err = abs(float(a[k])-float(b[k]))
                require(math.isfinite(err) and err<=tol,(tag,i,k,a[k],b[k],err,tol))
                errors[k] = max(errors.get(k,0),err)
                stats["numeric_cells"] += 1
            else:
                require(a[k]==b[k],(tag,i,k,a[k],b[k]))
    stats["tables"][tag] = dict(rows=len(actual),max_absolute_errors=errors)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--jar",type=Path,required=True)
    parser.add_argument("--mass-source",type=Path)
    parser.add_argument("--rscript",default="Rscript")
    parser.add_argument("--java",default="java")
    args = parser.parse_args()
    root = args.out.resolve()
    root.mkdir()
    jar = args.jar.resolve(strict=True)
    java = [args.java,"-jar",jar,"study-regression"]
    r = [args.rscript,"--vanilla"]
    stats = dict(numeric_cells=0,tables={},negative_controls=0)
    ref = root/"ordinal-reference"
    extra = [args.mass_source.resolve(strict=True)] if args.mass_source else []
    run([*r,HERE/"ordinal.R",ref,*extra],root)
    stats['ordinal_versions'] = table(ref/"versions.tsv")
    ordered = root/"ordered"
    run([*java,"polr","--input",ref/"inputs.tsv","--out",ordered,"--id","id","--response","stage",
         "--levels","none,sparse,moderate,frequent","--score","prs",
         "--terms","prs,age,sex,education,e4,e2,ancestry,pc1,pc2,pc3,pc4,pc5,pc6,pc7,pc8,pc9,pc10",
         "--factors","sex,ancestry","--references","sex=F,ancestry=g2"],root)
    for version in (["installed","archive"] if extra else ["installed"]):
        for name,numeric in dict(coefficients="estimate se z p odds_ratio lower upper",
                                 thresholds="estimate se",estimates="probability",fit="log_likelihood aic",
                                 design="",observed="proportion",excluded="").items():
            actual,expected = table(ordered/(name+".tsv")),table(ref/version/(name+".tsv"))
            compare(actual,expected,numeric.split(),stats,"ordinal."+version+"."+name,
                    1e-7 if name=="fit" else 3e-5,ignore=("iterations",))
    stats["ordered_prs"] = next(row for row in table(ordered/"coefficients.tsv") if row["term"]=="prs")
    visits = root/"visit-reference"
    run([*r,HERE/"reference.R",visits],root)
    for design in ("paper","archive","archive-decimal"):
        folder = root/design
        profile = design.split("-")[0]
        source = visits/("visits-decimal.tsv" if design=="archive-decimal" else "visits.tsv")
        run([*java,"trajectory","--input",source,"--out",folder,"--profile",profile,
             "--rscript",args.rscript],root)
        for name,cols in dict(coefficients="estimate se",predictions="age estimate se lower upper",
                              fit="log_likelihood residual_sd",variance="vcov sdcor",settings="").items():
            compare(table(folder/(name+".tsv")),table(visits/design/(name+".tsv")),
                    cols.split(),stats,design+"."+name,1e-7)
        actual = table(folder/"visits.tsv")
        for row in actual:
            del row["row"]
        compare(actual,table(visits/"eligible.tsv"),["age","age_centered","prs","score"],stats,
                design+".eligible",1e-10)
        keys = ("median_age","p10","p50","p90")
        cohort, = table(folder/"design.tsv")
        compare([{k:cohort[k] for k in keys}],table(visits/"cuts.tsv"),keys,stats,design+".cuts",1e-12)
        require(len(actual)==882 and len(table(folder/"excluded.tsv"))==4,design)
        require(len(table(folder/"predictions.tsv"))==164,design)
        require((folder/"trajectory.pdf").read_bytes().startswith(b"%PDF-"),design)
        require(not (folder/"model-input.tsv").exists(),design)
        runtime = table(folder/"runtime.tsv")
        require(runtime==stats.setdefault("runtime",runtime),"Runtime changed")
    require(table(root/"archive"/"settings.tsv")!=table(root/"archive-decimal"/"settings.tsv"),
            "Check integer and fractional reference values under this version of ggeffects")
    for name,options,code in [("absent",["--library",root/"nonexistent"],3),
                              ("invalid",["--profile","unknown"],2)]:
        folder = root/name
        profile = ["--profile","paper"] if name=="absent" else []
        run([*java,"trajectory","--input",visits/"visits.tsv","--out",folder,
             "--rscript",args.rscript,*profile,*options],root,code)
        require((folder/"WARNINGS.md").is_file() and not list(folder.glob("*.tsv")),name)
        stats["negative_controls"] += 1
    stats["status"] = "PASS"
    stats["references"] = {p.name:hashlib.sha256(p.read_bytes()).hexdigest()
                           for p in [ref/"inputs.tsv",visits/"visits.tsv",visits/"visits-decimal.tsv"]}
    with (root/"summary.json").open("x",encoding="utf8") as stream:
        json.dump(stats,stream,indent=2)
        stream.write("\n")
    print(stats["status"],stats["numeric_cells"],"numeric comparisons",len(stats["tables"]),"tables")


if __name__=="__main__":
    main()
