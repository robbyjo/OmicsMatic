"""Check public human APOC3 estimates across direct algebra and both OmicsMatic routes."""
import argparse
import json
import math
import subprocess
from pathlib import Path
from statistics import NormalDist

from p239_prepare import FIELDS, table, write


def closed_form(data, rho):
    x = [float(v["beta_exposure"])/float(v["se_outcome"]) for v in data]
    y = [float(v["beta_outcome"])/float(v["se_outcome"]) for v in data]
    if len(x) == 1:
        beta,se = y[0]/x[0],1/abs(x[0])
        q = None
    else:
        def inner(a,b):
            return (a[0]*b[0]+a[1]*b[1]-rho*(a[0]*b[1]+a[1]*b[0]))/(1-rho**2)
        precision = inner(x,x)
        se = 1/math.sqrt(precision)
        beta = inner(x,y)/precision
        residual = [b-beta*a for a,b in zip(x,y)]
        q = inner(residual,residual)
    margin = NormalDist().inv_cdf(.975)*se
    return dict(estimate=beta,std_error=se,ci_lower=beta-margin,ci_upper=beta+margin,
                p_value=math.erfc(abs(beta/se)/math.sqrt(2)),heterogeneity_q=q)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("panel","out","jar","library","rscript"):
        parser.add_argument("--"+name,required=True,type=Path)
    args = parser.parse_args()
    panel,out = args.panel.resolve(),args.out.resolve()
    out.mkdir()
    study = json.loads((panel/"selection.json").read_text())
    assert study["passes_dosage_r_squared_0_01"]
    rows = table(panel/"instruments.tsv")
    flipped = [dict(v) for v in rows]
    first = flipped[0]
    first["effect_allele"],first["other_allele"] = first["other_allele"],first["effect_allele"]
    for col in ("beta_exposure","beta_outcome"):
        first[col] = -float(first[col])
    ids = [r["variant_id"] for r in rows]
    dosage,hap = study["dosage_r"],study["haplotype_r"]
    scenarios = [
        ("signed_dosage",rows,dosage),("identity",rows,None),("signed_haplotypes",rows,hap),
        ("reflected_alleles",flipped,-dosage),("single_"+ids[0],rows[:1],None),("single_"+ids[1],rows[1:],None),
    ]
    fits = {}
    count = 0
    for label,variants,rho in scenarios:
        folder = out/label
        folder.mkdir()
        input_file = folder/"input.tsv"
        write(input_file,FIELDS,[[r[c] for c in FIELDS] for r in variants])
        ld_flags = []
        if rho is not None:
            ld = folder/"ld.tsv"
            write(ld,["variant_id",*ids],[[ids[0],1,rho],[ids[1],rho,1]])
            ld_flags = ["--ld",str(ld)]
        expected = closed_form(variants,0.0 if rho is None else rho)
        fits[label] = {"independent_calculation":expected,"max_absolute_differences":{}}
        for engine,flags in [("ivw",[]),("ivw-original",["--library",str(args.library.resolve()),
                               "--rscript",str(args.rscript.absolute()),"--require-version","0.10.0"])]:
            dest = folder/engine
            cmd = ["java","-jar",str(args.jar.resolve()),"mendelian-randomization",engine,
                   "--input",str(input_file),"--out",str(dest),"--model","default",*ld_flags,*flags]
            subprocess.run(cmd,cwd=folder,check=True,stdout=subprocess.PIPE,timeout=180)
            if engine == "ivw-original":
                row = table(dest/"estimates.tsv")[0]
                row["heterogeneity_q"] = table(dest/"model.tsv")[0]["heterogeneity_q"]
            else:
                row = table(dest/"ivw.tsv")[0]
            errors = []
            for key,want in expected.items():
                if want is None:
                    assert row[key] in ("NA","NaN"),(label,engine,key,row[key])
                    continue
                value = float(row[key])
                if not math.isclose(want,value,rel_tol=1e-10,abs_tol=1e-12):
                    raise ValueError((label,engine,key,value,want))
                errors.append(abs(value-want))
                count += 1
            fits[label]["max_absolute_differences"][engine] = max(errors)
        fits[label]["odds_ratio"] = math.exp(expected["estimate"])
        fits[label]["odds_ratio_ci"] = [math.exp(expected[k]) for k in ("ci_lower","ci_upper")]
    assert math.isclose(fits["signed_dosage"]["odds_ratio"],fits["reflected_alleles"]["odds_ratio"],rel_tol=1e-12)
    results = {**study,"status":"PASS","software_scope":"Cross-cohort comparison on two deCODE APOC3 signals and FinnGen R12 NAFLD",
               "original_package":"0.10.0","fits":fits,"numeric_comparisons":count,
               "paper_replication":"SKIPPED: P239 does not identify its three APOC3 instruments, signed LD matrix or all 1,649 test results."}
    (out/"P239-PUBLIC.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    print(json.dumps(fits["signed_dosage"],indent=2))


if __name__ == "__main__":
    main()
