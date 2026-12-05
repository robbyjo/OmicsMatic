"""Check scCODA 0.1.9 FDR and posterior numerical edge cases against the unchanged release methods."""
import argparse
import csv
import json
from pathlib import Path
from types import SimpleNamespace
import subprocess
import numpy as np
import pandas as pd
from sccoda.util import result_classes as rc
from effects_compare import sha, RESULT_CLASS_HASH


def evaluate(name,beta,intercepts,total,targets,base,jar):
    labels=["cell"+str(i) for i in range(len(intercepts))]
    covariates=["condition"+str(i) for i in range(beta.shape[1])]
    axes=pd.MultiIndex.from_product([covariates,labels],names=["Covariate","Cell Type"])
    # These original postprocessing methods require observed y, posterior beta and the model's reference flag.
    obj=SimpleNamespace(posterior={"beta":beta[None,:,:,:]},observed_data=SimpleNamespace(y=np.array([[total]])),
                        is_sccoda=True,model_specs={})
    alpha=pd.DataFrame({"mean":intercepts},index=labels)
    baseline=rc.CAResult.complete_alpha_df(obj,alpha)
    case=base/name
    case.mkdir()
    with (case/"statistics.tsv").open("w",newline="") as s,(case/"draws.tsv").open("w",newline="") as d:
        sw=csv.writer(s,delimiter="\t",lineterminator="\n"); dw=csv.writer(d,delimiter="\t",lineterminator="\n")
        sw.writerow(["covariate","cell_type","intercept","mean_sample_total"])
        dw.writerow(["covariate","cell_type",*[f"draw_{n}" for n in range(len(beta))]])
        for j,cv in enumerate(covariates):
            for k,ct in enumerate(labels):
                sw.writerow([cv,ct,intercepts[k],total])
                dw.writerow([cv,ct,*beta[:,j,k]])
    out={}
    for target in targets:
        orig=rc.CAResult.complete_beta_df(obj,baseline,pd.DataFrame(index=axes),target_fdr=target)
        obj.effect_df=orig.rename(columns={"final_parameter":"Final Parameter"})
        calls=rc.CAResult.credible_effects(obj)
        dest=case/str(target)
        with (case/(str(target)+".log")).open("w") as log:
            subprocess.run(["java","-jar",str(jar),"sccoda","effects","--statistics",str(case/"statistics.tsv"),
                            "--beta-draws",str(case/"draws.tsv"),"--fdr",str(target),"--out",str(dest)],stdout=log,stderr=log,check=True)
        with (dest/"results/effects.tsv").open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        assert list(axes)==[(r["covariate"],r["cell_type"]) for r in rows]
        assert list(calls)==[r["credible_effect"]=="true" for r in rows]
        for original,field in [("inclusion_prob","inclusion_probability"),("mean_nonzero","mean_nonzero"),
                               ("final_parameter","final_parameter"),("expected_sample","expected_sample"),("log_fold","log2_fold_change")]:
            assert np.allclose(orig[original],np.array([float(r[field]) for r in rows]),rtol=1e-13,atol=1e-14,equal_nan=True),(name,target,field)
        with (dest/"results/threshold.tsv").open() as f:
            threshold,=list(csv.DictReader(f,delimiter="\t"))
        assert float(threshold["applied_threshold"])==obj.model_specs["threshold_prob"]
        out[str(target)]=dict(ordered_rows=len(rows),source_threshold=obj.model_specs["threshold_prob"],
                              credible_calls=int(sum(calls)),matching_numeric_fields=5,all_credible_decisions_equal=True)
    return out


def main(args):
    assert sha(Path(rc.__file__))==RESULT_CLASS_HASH
    args.out.mkdir(parents=True,exist_ok=False)
    floor=np.zeros((10000,1,3));floor[:9501,0,1]=1.;floor[:9509,0,2]=-1.
    boundary=np.array([[[0.,1.,1.]],[[0.,1.,1.]],[[0.,1.,1.]],[[0.,0.,1.]]])
    special=np.array([[[0.001,1.], [0.,2.]], [[-0.001,-1.], [0.,-2.]], [[np.nan,1.], [0.,2.]], [[0.,-1.], [0.,-2.]]])
    with np.errstate(all="ignore"):
        cases={name:evaluate(name,b,alpha,total,levels,args.out,args.jar) for name,b,alpha,total,levels in [
            ("floored-inclusion",floor,[0.,0.,0.],20,[0.0492]),
            ("strict-global-boundary",boundary,[0.,0.,0.],30,[0.,0.125,1.]),
            ("epsilon-nan-and-cancellation",special,[0.,0.],20,[0.05]),
            ("empty-selection",np.zeros((4,1,2)),[0.,0.],0.,[0.05]),
            ("nonfinite-intercept",boundary,[float("nan"),0.,0.],30,[0.05]),
            ("exp-overflow",boundary,[1000.,0.,0.],30,[0.05])]}
    (args.out/"effects-edge-comparison.json").write_text(json.dumps(dict(status="passed",jar_sha256=sha(args.jar),
            original_result_classes_sha256=RESULT_CLASS_HASH,cases=cases),indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out",type=Path,required=True)
    cli.add_argument("--jar",type=Path,required=True)
    main(cli.parse_args())
