"""Compare a separately licensed MIT Python implementation and native multi-network scoring."""
import argparse
import json
from pathlib import Path
import subprocess
import warnings
from importlib import metadata

import pandas as pd
import pyviper
from original_compare import read_table, sha


def zero_panel():
    g = list("ABCDEFGHI")
    expr = pd.DataFrame({"forward":range(1,10), "reverse":range(9,0,-1),
                         "permuted":[7,1,4,9,5,2,8,3,6]}, index=g)
    rows = []
    definitions = {"A":{"Zero":["E"],"Shared":["A","B","C"],"OnlyA":["C","D"]},
                   "B":{"Zero":["E"],"Shared":["G","H","I"],"OnlyB":["F","I"]}}
    for net, regs in definitions.items():
        for reg, targets in regs.items():
            for i, target in enumerate(targets):
                rows.append([net, reg, target, 1.0, 1.0])
    return expr,pd.DataFrame(rows,columns=["network","regulator","target","tfmode","likelihood"])


def profile(data, edges, name, minimum, power, args):
    work = args.output/name
    work.mkdir()
    data.index.name = "gene"
    data.to_csv(work/"expression.tsv", sep="\t", float_format="%.17g")
    edges.to_csv(work/"networks.tsv",sep="\t",index=False,float_format="%.17g")
    nets = [pyviper.Interactome(n,z.drop(columns="network").rename(columns={"tfmode":"mor"}))
            for n,z in edges.groupby("network",sort=False)]
    with warnings.catch_warnings(record=True) as seen:
        warnings.simplefilter("always")
        score = pyviper.viper(data.T, nets, method=None, enrichment="aREA", mvws=power,
                              min_targets=minimum, eset_filter=False, njobs=1, verbose=False,
                              output_as_anndata=False)
    result = score.T
    result.index.name = "regulator"
    result.to_csv(work/"python.tsv",sep="\t",float_format="%.17g",na_rep="NaN")
    with (work/"java.log").open("xb") as stream:
        subprocess.run([args.java,"-Xmx1g","-jar",args.jar,"viper-activity","meta","--expression",
                        work/"expression.tsv","--regulon",work/"networks.tsv","--minsize",str(minimum),
                        "--eset-filter","false","--method","none","--mvws",str(power),"--out",work/"java"],
                       stdout=stream,stderr=subprocess.STDOUT,check=True,timeout=500)
    from math import isfinite, isnan
    h1,left = read_table(work/"python.tsv")
    h2,right = read_table(work/"java"/"activity.tsv")
    if len(set(h1))!=len(h1) or set(h1)!=set(h2) or left.keys()!=right.keys():
        raise ValueError("Sample and regulator sets differ")
    worst = 0.0
    outside = finite = 0
    special = []
    for reg,row in left.items():
        native_by_sample = dict(zip(h2[1:], right[reg]))
        for sample,a in zip(h1[1:],row):
            b = native_by_sample[sample]
            x,y = float(a.replace("NA","nan")),float(b.replace("NA","nan"))
            if not (isfinite(x) and isfinite(y)):
                if not (isnan(x) and isnan(y)) and x!=y:
                    special.append({"regulator":reg,"sample":sample,"python":a,"native":b})
                continue
            finite += 1
            err = abs(x-y)
            worst = max(worst,err)
            outside += err > 1e-8*max(1,abs(x))
    return {"genes":data.shape[0],"samples":data.shape[1],"regulators":len(left),"power":power,
            "networks":{n:sorted(s.regulator.unique()) for n,s in edges.groupby("network")},
            "sample_order_identical":h1==h2,"finite_scores":finite,"outside_tolerance":outside,"max_absolute_error":worst,
            "nonfinite_differences":special,"python_warnings":sorted(set(str(w.message) for w in seen)),
            "inputs":{f:sha(work/f) for f in ["expression.tsv","networks.tsv"]},
            "python_sha256":sha(work/"python.tsv"),"native_sha256":sha(work/"java"/"activity.tsv")}


def run(args):
    args.output.mkdir()
    expression = pd.read_table(args.bcell/"expression.tsv",index_col=0,float_precision="round_trip")
    raw = pd.read_table(args.bcell/"small-regulon.tsv",float_precision="round_trip")
    regulators = list(raw.regulator.unique())
    left = raw[raw.regulator.isin(regulators[:24])].copy()
    right = raw[raw.regulator.isin(regulators[8:]) & (raw.likelihood>=0.2)].copy()
    right["network"] = "weight_filtered"
    networks = pd.concat([left,right],ignore_index=True)
    profiles = {}
    for name,x,edges,minimum in [("bcell",expression,networks,20),("zero",*zero_panel(),1)]:
        for power in (1,2,4):
            key = name+"-power"+str(power)
            profiles[key]=profile(x,edges,key,minimum,power,args)
            print(key,profiles[key]["max_absolute_error"],profiles[key]["outside_tolerance"],
                  len(profiles[key]["nonfinite_differences"]),flush=True)
    return {"status":"MEASURED","tag":"1.0.10","git_commit":"f86bb900489daf18b749588f897ce70f2acc595b",
            "distribution_version_in_setup":"1.0.9","module_version":pyviper.__version__,
            "package_sha256":sha(args.jar),"pinned_sources_sha256":sha(args.sources/"pinned-sources.json"),
            "versions":{n:metadata.version(n) for n in ["numpy","scipy","pandas","scanpy","anndata","loompy","joblib","statsmodels","tqdm"]},
            "weight_scope":"Integer power. A list specifies manual assignments in this Python release. No R sigmoid comparison.",
            "profiles":profiles}


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for field in ("output","bcell","jar","sources","report"):
        parser.add_argument("--"+field,type=lambda s:Path(s).resolve(),required=True)
    parser.add_argument("--java",default="java")
    args=parser.parse_args()
    result=run(args)
    with args.report.open("x") as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write("\n")
