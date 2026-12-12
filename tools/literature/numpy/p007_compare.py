"""Compare native and original P007 classic NumPy polyfit, age conversions and printed lines."""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def digest(path):
    with path.open("rb") as f:
        h=hashlib.sha256()
        for block in iter(lambda:f.read(4<<20),b""):
            h.update(block)
        return h.hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("common","pairwise","native-common","native-pairwise","figure","jar","out"):
        parser.add_argument("--"+arg,type=Path,required=True)
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    fig=json.loads((args.figure/"figure.json").read_bytes())
    deposited=table(args.common/"deposited-ages.tsv")
    if (args.common/"deposited-ages.tsv").read_bytes() != (args.pairwise/"deposited-ages.tsv").read_bytes():
        raise ValueError("The two reconstructions used different deposited ages")
    species=("Human","Chimpanzee","Bonobo","Gorilla","Orangutan")
    report=dict(status="PASS",jar_sha256=digest(args.jar),comparison_numpy=np.__version__,
                study_numpy_version="unreported",sample_table_rows=len(deposited),grid_comparisons={},
                figure_against_table={},figure_measurements=fig)
    with (args.out/"original-fits.tsv").open("w",newline="") as output, (args.out/"individual-comparisons.tsv").open("w",newline="") as comparisons:
        w=csv.writer(output,delimiter="\t",lineterminator="\n")
        w.writerow(("grid","species","n","slope","intercept","rank","s1","s2","rcond","residual_ss"))
        measured=csv.writer(comparisons,delimiter="\t",lineterminator="\n")
        measured.writerow(("grid","table_row","species","age","deposit","inverse_from_original_numpy","inverse_from_native","inverse_from_figure"))
        for policy,prepared,native in (("common",args.common,args.native_common),("pairwise",args.pairwise,args.native_pairwise)):
            points=table(prepared/"points.tsv"); full=table(native/"fits.tsv")
            fits={row["series"]:row for row in full}
            if len(full)!=5 or set(fits)!=set(species) or len(points)!=10000:
                raise ValueError("Unexpected series or point count")
            result=dict(points_sha256=digest(prepared/"points.tsv"),native_sha256=digest(native/"fits.tsv"),species={})
            units=json.loads((prepared/"prepared.json").read_bytes())["species"]
            for sp in species:
                obs=[row for row in points if row["series"]==sp]
                x=np.array([float(r["x"]) for r in obs]); y=np.array([float(r["y"]) for r in obs])
                direct=np.polyfit(x,y,1)
                beta,residual,rank,singular,rcond=np.polyfit(x,y,1,full=True)
                j=fits[sp]
                if len(x)!=2000 or int(j["rank"])!=rank or int(j["n"])!=2000 or len(residual)!=1:
                    raise ValueError("Unexpected rank or sample size for "+sp)
                original=np.array([*beta,*singular,rcond,*residual])
                packed=np.array([float(j[k]) for k in ("slope","intercept","singular_1","singular_2","rcond","residual_ss")])
                np.testing.assert_allclose(packed,original,rtol=2e-11,atol=1e-11)
                np.testing.assert_allclose(beta,direct,rtol=1e-15,atol=1e-15)
                w.writerow((policy,sp,len(x),*direct,rank,*singular,rcond,*residual))
                m,a=direct
                plot=fig["species"][sp]
                diffs,fig_diffs=[],[]
                skipped=0
                for idx,row in enumerate(deposited,1):
                    if row["species"]!=sp:
                        continue
                    if "NA" in (row["age"],row["human_age"]):
                        skipped+=1
                        continue
                    age,adjusted=float(row["age"]),float(row["human_age"])
                    conversion=(age-a)/m
                    native_conversion=(age-packed[1])/packed[0]
                    inferred=(age-plot["intercept"])/plot["slope"]
                    diffs.append(abs(conversion-adjusted));fig_diffs.append(abs(inferred-adjusted))
                    measured.writerow((policy,idx,sp,age,adjusted,conversion,native_conversion,inferred))
                result["species"][sp]=dict(n=len(x),numpy_slope=float(m),numpy_intercept=float(a),
                    native_slope=float(packed[0]),native_intercept=float(packed[1]),
                    coefficient_errors=list(map(float,np.abs(packed[:2]-direct))),
                    design_rank=int(rank),maximum_singular_value_error=float(np.max(abs(packed[2:4]-singular))),
                    residual_ss_error=float(abs(packed[-1]-residual[0])),rcond_equal=bool(packed[4]==rcond),
                    complete_deposited_age_rows=len(diffs),excluded_incomplete_age_rows=skipped,
                    exact_or_within_1e_7_years=int(np.count_nonzero(np.array(diffs)<1e-7)),
                    max_abs_inverse_error_years=float(max(diffs)),mean_abs_inverse_error_years=float(np.mean(diffs)),
                    figure_slope_minus_original=float(plot["slope"]-m),figure_intercept_minus_original=float(plot["intercept"]-a),
                    observed_human_age_range=units[sp]["human_age_range"])
                report["figure_against_table"][sp]=dict(n=len(fig_diffs),max_abs_inverse_error_years=float(max(fig_diffs)),
                    mean_abs_inverse_error_years=float(np.mean(fig_diffs)))
            report["grid_comparisons"][policy]=result
    (args.out/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
