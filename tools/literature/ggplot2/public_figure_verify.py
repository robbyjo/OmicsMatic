"""Compare published ggplot2 commands to original layers for the P073 and P114 studies."""
import argparse
import csv
import hashlib
import json
import math
import subprocess
from pathlib import Path


def rows(path):
    with path.open(encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def compare(actual, expected, fields, sort_keys):
    def key(row):
        return tuple(float(row[k]) for k in sort_keys)
    a, b = sorted(rows(actual), key=key), sorted(rows(expected), key=key)
    if len(a) != len(b) or len({key(r) for r in b}) != len(b):
        raise ValueError(f"Row count or reference keys differ: {actual}")
    errors = {f:0. for f in fields}
    for i,(r,s) in enumerate(zip(a,b)):
        for f in fields:
            first,second = float(r[f]),float(s[f])
            if not (math.isfinite(first) and math.isfinite(second)):
                raise ValueError(f"Nonfinite layer value {actual}/{i}/{f}")
            errors[f] = max(errors[f],abs(first-second))
            if not math.isclose(first,second,rel_tol=1e-10,abs_tol=1e-12):
                raise ValueError(f"Numeric discrepancy {actual}/{i}/{f}: {first} vs {second}")
    return {"rows":len(b),"fields":fields,"max_absolute_difference":errors,
            "actual_sha256":sha(actual),"reference_sha256":sha(expected)}


def run(args):
    ref = args.reference
    cells = ",".join(r["cell"] for r in rows(ref/"p073-figure-points.tsv"))
    # The ggplot2 reference stores one row per explicit cell level in factor order.
    if len(set(cells.split(","))) != 19:
        raise ValueError("Missing cell-type levels")
    results = {}
    def invoke(name, operation, options, expected):
        dest = args.out/name
        cmd = ["java","-Xmx1g","-jar",str(args.jar),"ggplot2",operation,*map(str, options),"--out",str(dest)]
        if operation=="render-original":
            cmd.extend(["--rscript",str(args.rscript),"--library",str(args.library),"--require-version",args.version])
        else:
            cmd.extend(["--stat-version",args.version])
        with (args.out/(name+".log")).open("x") as log:
            subprocess.run(cmd,stdout=log,stderr=subprocess.STDOUT,check=True)
        image = dest/"figure.png"
        with image.open("rb") as source:
            if source.read(8)!=b"\x89PNG\r\n\x1a\n":
                raise ValueError("Missing PNG figure")
        metrics = {file:compare(dest/file, ref/target, fields, key)
                   for file,target,fields,key in expected}
        results[name] = {"tables":metrics,"figure_bytes":image.stat().st_size,"figure_sha256":sha(image),
                         "warnings":(dest/"WARNINGS.md").read_text() if (dest/"WARNINGS.md").is_file() else ""}
    for prefix in ("p073-figure","p073-workbook"):
        pt = ["x","y"]
        bar = ["x","count","y","ymin","ymax","xmin","xmax"]
        order = ["--x-type","factor","--x-levels",cells]
        invoke(prefix+"-compound","render-original",["--layers",ref/(prefix+"-spec.tsv"),*order,
                "--fill-type","factor","--fill-levels","1,2,3,4,>=5",
                "--fill-values","#ADD8E6,#BFEFFF,#B2DFEE,#9AC0CD,#68838B"],
               [("layer-1.tsv",prefix+"-bar-reference.tsv",bar,["x","ymin"]),
                ("layer-2.tsv",prefix+"-point-reference.tsv",pt,["x"])])
        invoke(prefix+"-point","render",["--input",ref/(prefix+"-points.tsv"),"--geom","point","--x","cell",
               "--y","normalized",*order],[("layer.tsv",prefix+"-point-reference.tsv",pt,["x"])])
    box_fields = ["PANEL","x","group","xmin","xmax","ymin","lower","middle","upper","ymax","notchlower","notchupper"]
    for op in ("render","render-original"):
        invoke("p114-"+op,op,["--input",ref/"p114-constraint.tsv","--geom","boxplot","--x","group","--y","pLI",
                              "--x-levels","nonrisk,risk","--facet","cnv"],
               [("layer.tsv","p114-ggplot-reference.tsv",box_fields,["PANEL","x"]),
                ("outliers.tsv","p114-outlier-reference.tsv",["layer_row","outlier_index","value"],["layer_row","outlier_index"])])
    return {"status":"PASS","ggplot2_version":args.version,"jar_sha256":sha(args.jar),"comparisons":results}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for n in ("jar","reference","rscript","library","out"):
        p.add_argument(n,type=Path)
    p.add_argument("version",choices=["3.4.2","4.0.3"])
    args=p.parse_args()
    args.out.mkdir()
    report=run(args)
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    main()
