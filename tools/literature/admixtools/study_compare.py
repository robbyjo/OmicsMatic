"""Compare the Ranis and Shimao packaged qpDstat output to the published supplementary values."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
from statistics import correlation, median


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        while chunk := f.read(1024*1024):
            h.update(chunk)
    return h.hexdigest()


def results(path):
    with (path/"results.tsv").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    keys = [tuple(r[f"population{n}"] for n in range(1,5)) for r in rows]
    if len(set(keys)) != len(rows) or not rows:
        raise ValueError("Unexpected duplicate or empty run")
    return dict(zip(keys,rows))


def compare(x,y):
    if len(x)!=len(y) or not x:
        raise ValueError("Incomplete comparison")
    return {"rows":len(x),"same_sign":sum((a>0)==(b>0) and (a<0)==(b<0) for a,b in zip(x,y)),
            "same_abs_z_above_3":sum((abs(a)>3)==(abs(b)>3) for a,b in zip(x,y)),
            "equal_at_published_precision":sum(a==b for a,b in zip(x,y)),
            "pearson":correlation(x,y),"median_absolute_difference":median(abs(a-b) for a,b in zip(x,y)),
            "maximum_absolute_difference":max(abs(a-b) for a,b in zip(x,y))}


def compare_study(selection_file, runs, jar, sources):
    base = json.loads(selection_file.read_text())
    original = base.pop("comparisons")
    p025 = base["study"]=="P025"
    expected = {tuple(row["groups"]) for row in original}
    summary = {"selection":base, "jar_sha256":digest(jar), "genotype_sources":json.loads(sources.read_text()), "runs":{}}
    for name,path in runs.items():
        data=results(path)
        if set(data)!=expected:
            raise ValueError(f"Wrong quartet set in {name}")
        comparison=[]
        for t in original:
            row=data[tuple(t["groups"])]
            r={"groups":t["groups"],"paper_z":t["z" if p025 else "published_z"],"runtime_z":float(row["Z"]),
               "runtime_snps":int(row["SNPs"]),"runtime_se":float(row["standard_error"])}
            if p025:
                r.update(sheet=t["sheet"], row=t["row"],paper_f4=t["f4"],paper_se=t["se"],
                         paper_snps=t["snps"],runtime_f4=float(row["f4"]))
                if name=="full_deposit":
                    r.update(independent_f4=t["oracle_f4"],independent_snps=t["oracle_snps"])
                    if abs(r["independent_f4"]-r["runtime_f4"])>5.00001e-7 or r["runtime_snps"]!=r["independent_snps"]:
                        raise ValueError("Independent f4 or complete-case count differs from upstream")
            else:
                r.update(workbook_row=t["workbook_row"],workbook_col=t["workbook_col"],runtime_d=float(row["D"]))
            comparison.append(r)
        stats=compare([r["paper_z"] for r in comparison],[r["runtime_z"] for r in comparison])
        stats["min_max_runtime_snps"]=[min(r["runtime_snps"] for r in comparison),max(r["runtime_snps"] for r in comparison)]
        if p025:
            stats["f4_same_sign"]=sum((r["runtime_f4"]>0)==(r["paper_f4"]>0) and (r["runtime_f4"]<0)==(r["paper_f4"]<0) for r in comparison)
            stats["min_max_published_snps"]=[min(r["paper_snps"] for r in comparison),max(r["paper_snps"] for r in comparison)]
        summary["runs"][name]={"statistics":stats,"original_results_sha256":digest(path/"results.tsv"),
                               "parameters":(path/"parameters.par").read_text().splitlines(),"comparisons":comparison}
    return summary


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    for flag in ["selection","sources","jar","out"]:
        p.add_argument("--"+flag,type=Path,required=True)
    p.add_argument("--run",nargs=2,metavar=("LABEL","DIR"),action="append",required=True)
    a=p.parse_args()
    summary=compare_study(a.selection,{k:Path(v) for k,v in a.run},a.jar,a.sources)
    with a.out.open("x") as f: json.dump(summary,f,indent=2,allow_nan=False); f.write("\n")
