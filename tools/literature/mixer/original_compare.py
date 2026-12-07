"""Compare complete original MiXeR run objects and independently check model/optimizer and source-figure results."""
import argparse
from collections import Counter
import csv
from datetime import datetime
import hashlib
import json
import math
from pathlib import Path
import re
import statistics


def digest(path):
    with path.open("rb") as stream: return hashlib.file_digest(stream,"sha256").hexdigest()


def compare(left, right, counts, path, maxima):
    if isinstance(left,dict):
        if not isinstance(right,dict) or left.keys()!=right.keys():raise AssertionError(f"Object keys differ at {path}")
        for k in left.keys():compare(left[k],right[k],counts,path+"."+k,maxima)
    elif isinstance(left,list):
        if not isinstance(right,list) or len(left)!=len(right):raise AssertionError(f"Array size differs at {path}")
        for x,y in zip(left,right):compare(x,y,counts,path+"[]",maxima)
    elif isinstance(left,(int,float)) and not isinstance(left,bool):
        if not isinstance(right,(int,float)):raise AssertionError(f"Missing numerical field at {path}")
        counts["numeric"]+=1
        if math.isfinite(left) and math.isfinite(right):
            delta=abs(left-right)
            maxima[0]=max(maxima[0],delta)
            maxima[1]=max(maxima[1],delta/max(abs(left),abs(right),1))
            if left==right and math.copysign(1.0,left)==math.copysign(1.0,right):counts["exact_numeric"]+=1
            elif left==0 and right==0:counts["different_zero_sign"]+=1
            if not math.isclose(left,right,abs_tol=1e-10,rel_tol=1e-10):
                raise AssertionError(f"Scientific divergence at {path}: {left} versus {right}")
        elif (math.isnan(left) and math.isnan(right)) or left==right:
            counts["matching_nonfinite"]+=1
            kind="NaN" if math.isnan(left) else ("positive_infinity" if left>0 else "negative_infinity")
            counts["matching_"+kind]+=1
        else:raise AssertionError(f"Nonfinite mismatch at {path}")
    else:
        if left!=right:raise AssertionError(f"Value mismatch at {path}: {left} versus {right}")
        counts["matching_other"]+=1


def density_seconds(path):
    markers={}
    pattern=re.compile(r"^(\d{8} \d{2}:\d{2}:\d{2}\.\d+)\s+([<>])calc_unified_bivariate_pdf\(")
    with path.open() as stream:
        for line in stream:
            match=pattern.match(line)
            if match:
                if match.group(2) in markers:raise ValueError("Repeated density marker in "+str(path))
                markers[match.group(2)]=datetime.strptime(match.group(1),"%Y%m%d %H:%M:%S.%f")
    if set(markers)!={"<",">"}:raise ValueError("Missing completed density markers in "+str(path))
    return (markers["<"]-markers[">"]).total_seconds()


def fit_report(model):
    ci={k:x["point_estimate"] for k,x in model["ci"].items()};o=model["options"]
    ns=o["num_snp"];het=o["totalhet"]
    if model["analysis"]=="univariate":
        expected={"nc":ci["pi"]*ns,"nc@p9":0.319*ci["pi"]*ns,"h2":ci["sig2_beta"]*ci["pi"]*het}
    else:
        p,q,s=(ci[k] for k in ("pi1","pi2","pi12"))
        expected={"pi1u":p+s,"pi2u":q+s,"dice":2*s/(p+q+2*s),"rg":s*ci["rho_beta"]/math.sqrt((p+s)*(q+s)),
                  "nc1@p9":0.319*ns*p,"nc2@p9":0.319*ns*q,"nc12@p9":0.319*ns*s,
                  "h2_T1":ci["sig2_beta_T1"]*(p+s)*het,"h2_T2":ci["sig2_beta_T2"]*(q+s)*het}
    errs={k:abs(ci[k]-v) for k,v in expected.items()}
    if max(errs.values())>1e-10:raise AssertionError("Incorrect architecture identity in original output")
    undefined_curves={}
    for group in ("qqplot","qqplot_bins"):
        value=model.get(group,[])
        panels=value if isinstance(value,list) else [value]
        for metric in ("data_logpvec","model_logpvec"):
            values=[v for panel in panels for v in panel.get(metric,[])]
            na=sum(math.isnan(v) for v in values)
            inf=sum(math.isinf(v) for v in values)
            if na or inf:undefined_curves[group+"."+metric]=dict(total=len(values),nan=na,infinite=inf)
    return dict(original_architecture=ci,undefined_qq_fields=undefined_curves,independent_max_abs_identity_error=max(errs.values()),
                independent_fields=list(expected),statistics_per_field={k:list(v.keys()) for k,v in model["ci"].items()},
                original_num_snp=ns,original_num_tag=o["num_tag"],effective_weight=o["sum_weights"],
                fit_sequence=o["fit_sequence"],output_keys=sorted(model),optimizer_stages=[v[0] for v in model["optimize"]])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--original",type=Path,required=True);p.add_argument("--packaged",type=Path)
    p.add_argument("--jar",type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();records={}
    for rep in (1,2):
        for mode in ("fit1","test1","fit2","test2"):
            for trait in ((1,2) if mode.endswith("1") else (None,)):
                case=f"partial.{trait}.{mode}.rep{rep}" if trait else f"partial.{mode}.rep{rep}"
                src=a.original/(case+".json")
                ref=json.loads(src.read_bytes());record=fit_report(ref)
                record["original_sha256"]=digest(src)
                if mode=="test2":record["standalone_density_seconds"]=density_seconds(a.original/(case+".log"))
                if mode.startswith("test"):
                    required={"power","qqplot","qqplot_bins"} if trait else {"pdf","pdf_zgrid","qqplot"}
                    if not required<=set(ref):raise ValueError(f"Incomplete original test curves: {case}")
                if a.packaged:
                    out=a.packaged/case;raw=out/"original/model.json"
                    tested=json.loads(raw.read_bytes());counts=Counter();maxima=[0.0,0.0]
                    if mode=="test2":record["packaged_density_seconds"]=density_seconds(out/"original/model.log")
                    if ref.keys()!=tested.keys():raise ValueError("Different original root keys")
                    # Files are staged into different run directories. All remaining options and all scientific fields are compared.
                    path_options={"out","lib","log","bim_file","ld_file","extract","exclude","trait1_file","trait2_file",
                                  "load_params_file","trait1_params_file","trait2_params_file"}
                    adjusted={k:v for k,v in ref["options"].items() if k not in path_options}
                    adjusted2={k:v for k,v in tested["options"].items() if k not in path_options}
                    # Upstream records str(args.func), including a process-specific Python memory address.
                    pattern=r"^<function (\w+) at 0x[0-9a-fA-F]+>$"
                    for item in (adjusted,adjusted2):
                        callback=re.fullmatch(pattern,item["func"])
                        if callback is None:raise ValueError("Unexpected original callback representation")
                        item["func"]=callback.group(1)
                    compare(adjusted,adjusted2,counts,"options",maxima)
                    per_group={}
                    for key in sorted(set(ref)-{"options"}):
                        local=Counter();peaks=[0.0,0.0];compare(ref[key],tested[key],local,key,peaks)
                        counts.update(local);maxima=[max(x,y) for x,y in zip(maxima,peaks)];per_group[key]=dict(local)
                    with (out/"results.tsv").open(newline="") as stream:
                        reader=csv.DictReader(stream,delimiter="\t")
                        if reader.fieldnames!=["metric","summary","value"]:raise ValueError("Incorrect results table header")
                        rows=list(reader)
                    flattened={(r["metric"],r["summary"]):float(r["value"]) for r in rows}
                    intended={(metric,stat):number for metric,stats in ref["ci"].items() for stat,number in stats.items()}
                    if len(rows)!=len(flattened) or flattened.keys()!=intended.keys():raise ValueError("Missing or duplicate result rows")
                    tab_counts=Counter();tab_maxima=[0.0,0.0]
                    for k,v in intended.items():compare(v,flattened[k],tab_counts,"results.tsv."+str(k),tab_maxima)
                    record["results_table"]=dict(rows=len(rows),matching=dict(tab_counts),max_absolute_difference=tab_maxima[0])
                    status=json.loads((out/"analysis-status.json").read_bytes())
                    if status["exit_code"]!=0:raise ValueError(f"Nonzero project exit for {case}")
                    record["adapter"]=dict(status=status,model_sha256=digest(raw),compared=dict(counts),group_counts=per_group,
                                           max_abs_difference=maxima[0],max_scaled_difference=maxima[1],excluded_path_options=sorted(path_options))
                records[case]=record
    bivar=[records[f"partial.fit2.rep{r}"]["original_architecture"] for r in (1,2)]
    names=("nc1@p9","nc2@p9","nc12@p9","rg")
    summary={key:dict(replicate_points=[v[key] for v in bivar],mean=statistics.mean(v[key] for v in bivar),
                      population_sd=statistics.pstdev(v[key] for v in bivar)) for key in names}
    printed={"nc1@p9":0.02,"nc2@p9":0.02,"nc12@p9":0.02,"rg":-0.17}
    for key,v in summary.items():
        unit=1 if key=="rg" else 1000;v["reported_20_replicate_figure"]=printed[key];v["two_replicate_value_in_display_units"]=v["mean"]/unit
        v["two_replicate_matches_printed_precision"]=f"{v['mean']/unit:.2f}"==f"{printed[key]:.2f}"
    result=dict(status="PASS",source_release="1.3.0",source_commit="ae2bd1c43d3c4b1e006fe2025c38b1dfacb1e87b",
                observations=records,partial_figure_comparison=summary,stages=len(records),
                scientific_numeric_tolerance=dict(absolute=1e-10,relative=1e-10))
    if a.jar:result["packaged_jar_sha256"]=digest(a.jar)
    with a.out.open("x") as out:json.dump(result,out,indent=2,allow_nan=False);out.write("\n")


if __name__=="__main__":
    main()
