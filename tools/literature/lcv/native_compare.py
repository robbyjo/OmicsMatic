"""Compare native LCV to the original human-GWAS fits and all primary jackknife moments."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import subprocess

FIELDS = dict(zscore="zscore", p_gcp_zero="pval.gcpzero.2tailed", gcp="gcp.pm", gcp_se="gcp.pse",
              rho="rho.est", rho_se="rho.err", p_gcp_plus1="pval.fullycausal1",
              p_gcp_minus1="pval.fullycausal2", h2_z1="h2.zscore1", h2_z2="h2.zscore2")
CASES = {
    "height-bmi": ("height-bmi", []), "swapped": ("bmi-height", []),
    "negated": ("height-negated-bmi", []),
    "weighted": ("weighted", ["--blocks","41","--sig-threshold","30"]),
    "fixed": ("height-bmi", ["--blocks","27","--trait-intercept","fixed","--cross-intercept","fixed",
                              "--n1","1","--n2","1","--overlap-intercept","-0.05"]),
    "fixed-cross": ("height-bmi", ["--blocks","31","--cross-intercept","fixed","--overlap-intercept","0"])
}

def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()

def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream,delimiter="\t"))

def field_difference(observed, expected):
    a,b=float(observed),float(expected)
    if not math.isfinite(a) or not math.isfinite(b):
        raise ValueError("Undefined statistic in this benchmark")
    return abs(a-b), abs(a-b)/max(1,abs(b))

def compare_tables(actual, direct, keys):
    assert len(actual)==len(direct)
    errors={}
    for key in keys:
        pairs=[field_difference(a[key],b[key]) for a,b in zip(actual,direct)]
        errors[key]={"entries":len(pairs),"max_abs":max(t[0] for t in pairs),"max_scaled":max(t[1] for t in pairs)}
    return errors

def main(a):
    profile=a.out / "fits"
    profile.mkdir(parents=True,exist_ok=False)
    reports={}
    for name,(panel,options) in CASES.items():
        dataset=a.original / "input" / (panel+".tsv")
        command=["java","-Xmx2g","-jar",str(a.jar),"lcv","fit","--input",str(dataset),"--out",str(profile/name),*options]
        with (profile/(name+".log")).open("w") as stream:
            subprocess.run(command,stdout=stream,stderr=subprocess.STDOUT,check=True)
        native=table(profile/name/"result.tsv")
        assert len(native)==1
        direct=a.original/"direct"/name/"expected.tsv"
        with direct.open() as stream: reference=dict(csv.reader(stream,delimiter="\t"))
        fields={}
        for key,source in FIELDS.items():
            x,y=float(native[0][key]),float(reference[source])
            absolute,scaled=field_difference(x,y)
            data=dict(native=x,original=y,absolute_difference=absolute,scaled_difference=scaled)
            if key.startswith("p_"):
                data["absolute_log10_difference"]=0.0 if x==y else abs(math.log10(x)-math.log10(y))
            fields[key]=data
        reports[name]=dict(input_sha256=digest(dataset),options=options,expected_sha256=digest(direct),
                           native_result_sha256=digest(profile/name/"result.tsv"),fields=fields)
    primary=profile/"height-bmi"
    blocks=compare_tables(table(primary/"jackknife.tsv"),table(a.moments/"jackknife.tsv"),
                          ["first_omitted_row","last_omitted_row","rho","cumulant31","cumulant13","scale1","scale2",
                           "intercept1","intercept2","intercept12"])
    grid=compare_tables(table(primary/"posterior.tsv"),table(a.moments/"posterior.tsv"),
                        ["gcp","statistic","likelihood","posterior_mass"])
    all_fields=[v for r in reports.values() for v in r["fields"].values()]
    max_scaled=max(f["scaled_difference"] for f in all_fields)
    max_log=max(f.get("absolute_log10_difference",0) for f in all_fields)
    passed=max_scaled<1e-7 and max_log<1e-6 and all(v["max_scaled"]<1e-7 for v in [*blocks.values(),*grid.values()])
    record=dict(status="PASS" if passed else "DISCREPANCY",cohort="UK Biobank round 2 height and BMI summary statistics",
                aligned_variants=990725,jar_sha256=digest(a.jar),profiles=reports,jackknife=blocks,grid=grid,
                maximum_summary_scaled_difference=max_scaled,maximum_summary_absolute_log10_p_difference=max_log,
                direct_moment_sha256={n:digest(a.moments/n) for n in ("jackknife.tsv","posterior.tsv")})
    (a.out/"NATIVE-COMPARISON.json").write_text(json.dumps(record,indent=2,allow_nan=False)+"\n")
    print(record["status"],"summary fields",len(all_fields),"max scaled",max_scaled,"max log10 P",max_log)
    if not passed:raise SystemExit(1)

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("jar","original","moments","out"):parser.add_argument("--"+name,type=Path,required=True)
    main(parser.parse_args())
