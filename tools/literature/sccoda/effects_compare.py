"""Compare native offline effects with unmodified scCODA 0.1.9 CAResult on one saved original posterior."""
import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

import arviz as az
import numpy as np
from sccoda.util import result_classes as rc

RESULT_CLASS_HASH = "81f72e7aa4ae843984dd07297399134b1f964e69bf910f1020eb84073d924b89"


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as file:
        for block in iter(lambda: file.read(1024*1024),b""):
            digest.update(block)
    return digest.hexdigest()


def write_inputs(base, result):
    alpha, _ = result.summary_prepare()
    groups=list(result.posterior.coords["covariate"].values)
    types=list(result.posterior.coords["cell_type"].values)
    beta=np.array(result.posterior["beta"])[0]
    total=np.mean(np.sum(np.asarray(result.observed_data.y),axis=1))
    with (base/"expected-statistics.tsv").open("w",encoding="utf-8",newline="") as full, \
            (base/"skeleton.tsv").open("w",encoding="utf-8",newline="") as skeleton, \
            gzip.open(base/"chain0.tsv.gz","wt",encoding="utf-8",newline="") as draws:
        f,s,d=[csv.writer(x,delimiter="\t",lineterminator="\n") for x in (full,skeleton,draws)]
        f.writerow(["covariate","cell_type","intercept","inclusion_probability","mean_nonzero","mean_sample_total"])
        s.writerow(["covariate","cell_type","intercept","mean_sample_total"])
        d.writerow(["covariate","cell_type",*[f"draw_{i}" for i in range(beta.shape[0])]])
        for j,group in enumerate(groups):
            for k,cell in enumerate(types):
                draw=beta[:,j,k]
                kept=draw[np.abs(draw)>0.001]
                intercept=float(alpha.loc[cell,"Final Parameter"])
                f.writerow([group,cell,repr(intercept),repr(len(kept)/len(draw)),repr(float(np.mean(kept)) if len(kept) else 0.),repr(float(total))])
                s.writerow([group,cell,repr(intercept),repr(float(total))])
                d.writerow([group,cell,*map(repr,map(float,draw))])


def compare(jar, directory, statistics, result, level, mode, ref):
    name=mode+"-"+str(level)
    dest=directory/name
    command=["java","-jar",str(jar),"sccoda","effects","--statistics",str(statistics),"--reference",ref,
             "--fdr",str(level),"--out",str(dest)]
    if mode!="summary":
        command.extend(["--beta-draws",str(directory/"chain0.tsv.gz")])
    with (directory/(name+".log")).open("xb") as log:
        subprocess.run(command,stdout=log,stderr=log,check=True)
    report = statistics.parent/"run.json"
    source_unreportable = False
    if report.exists():
        fit = json.loads(report.read_bytes())
        assert fit["outputs_sha256"]["effect-statistics.tsv"] == sha(statistics)
        sampling = fit["sampling"]
        source_unreportable = (fit.get("inference_status") == "unreportable" or
                               ("inference_status" not in fit and
                                (sampling["acceptance_rate"] == 0 or sampling["divergences"] == sampling["retained_draws"])))
    warnings = dest/"WARNINGS.md"
    warning_inherited = warnings.exists() and "UNREPORTABLE FIT." in warnings.read_text(encoding="utf-8")
    assert warning_inherited == source_unreportable
    intercept,effect=result.summary_prepare(est_fdr=level)
    credible=result.credible_effects(est_fdr=level)
    with (dest/"results/effects.tsv").open(encoding="utf-8") as f:
        rows=list(csv.DictReader(f,delimiter="\t"))
    want=list(effect.index)
    if [(r["covariate"],r["cell_type"]) for r in rows]!=want: raise ValueError("Native ordered effects differ")
    if [r["credible_effect"]=="true" for r in rows]!=list(credible): raise ValueError("Credible changes differ")
    metrics={}
    fields={"inclusion_probability":effect["Inclusion probability"], "final_parameter":effect["Final Parameter"],
            "expected_sample":effect["Expected Sample"], "log2_fold_change":effect["log2-fold change"],
            "intercept":[intercept.loc[t,"Final Parameter"] for _,t in want],
            "baseline_expected_sample":[intercept.loc[t,"Expected Sample"] for _,t in want]}
    for key,expected in fields.items():
        a=np.asarray(expected,dtype="float64")
        b=np.array([float(r[key]) for r in rows])
        if not np.allclose(a,b,equal_nan=True,rtol=1e-12,atol=1e-13): raise ValueError("Original "+key+" differs")
        finite=np.isfinite(a)&np.isfinite(b)
        metrics[key]={"values":len(a),"both_finite":int(sum(finite)),
                      "max_absolute_error":float(np.max(np.abs(a[finite]-b[finite]))) if finite.any() else 0.,
                      "different_finite":int(np.sum(a[finite]!=b[finite]))}
    with (dest/"results/threshold.tsv").open(encoding="utf-8") as f:
        threshold,=list(csv.DictReader(f,delimiter="\t"))
    if float(threshold["applied_threshold"])!=result.model_specs["threshold_prob"]: raise ValueError("Threshold differs")
    return dict(target_fdr=level, ordered_ids_equal=True, applied_threshold_matches=True, all_credible_calls_equal=True,
                source_fit_statistics_verified=report.exists(), unreportable_fit_warning_inherited=warning_inherited, fields=metrics)


def main(args):
    if sha(Path(rc.__file__))!=RESULT_CLASS_HASH: raise ValueError("Select the unmodified scCODA 0.1.9 result classes")
    data=az.from_netcdf(args.posterior)
    celltypes=list(data.posterior.coords["cell_type"].values)
    ref=celltypes.index(args.reference)
    result=rc.CAResult({},{"reference":ref},**{g:getattr(data,g) for g in data.groups()})
    args.out.mkdir(parents=True,exist_ok=False)
    write_inputs(args.out,result)
    cases={}
    for level in (0.,0.05,0.2,1.):
        for mode,source in (("summary",args.statistics),("draws",args.out/"skeleton.tsv"),("both",args.statistics)):
            cases[mode+"-"+str(level)]=compare(args.jar,args.out,source,result,level,mode,args.reference)
    record=dict(jar_sha256=sha(args.jar),original_result_classes_sha256=RESULT_CLASS_HASH,original_release="0.1.9",
                dimensions={"draws_in_chain0":int(data.posterior.sizes["draw"]),"covariates":int(data.posterior.sizes["covariate"]),
                            "cell_types":len(celltypes)},status="passed",cases=cases)
    (args.out/"effects-comparison.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--posterior",type=Path,required=True)
    p.add_argument("--statistics",type=Path,required=True)
    p.add_argument("--reference",required=True)
    p.add_argument("--jar",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    main(p.parse_args())
