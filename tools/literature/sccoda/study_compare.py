"""Qualify sampled human study fits separately from exact postprocessing on a shared posterior."""
import argparse
import hashlib
import json
import re
from pathlib import Path
import warnings

import arviz as az
import numpy as np
import pandas as pd
import xarray as xr
from sccoda.util.result_classes import CAResult


def table(path, effect):
    return pd.read_csv(path,sep="\t",index_col=[0,1] if effect else 0,float_precision="round_trip")


def errors(a,b):
    if not a.index.equals(b.index) or not a.columns.equals(b.columns):
        raise ValueError("Different effect-table axes")
    stats={}
    for col in a:
        x=a[col].values; y=b[col].values
        if not np.array_equal(np.isfinite(x),np.isfinite(y)):
            raise ValueError("Non-finite masks differ for "+col)
        usable=np.isfinite(x)
        stats[col]=float(np.max(np.abs(x[usable]-y[usable]))) if usable.any() else 0.
    return stats


def digest(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(2**20),b""):
            h.update(chunk)
    return h.hexdigest()


def fixed(posterior,reference,outputs):
    cats=list(posterior.posterior.cell_type.values)
    original=CAResult(sampling_stats={},model_specs={"reference":cats.index(reference),"formula":"Condition"},
                      **{g:getattr(posterior,g) for g in posterior.groups()})
    at05={}
    scoped={}
    first=None
    for target in [.05,.001]:
        original.set_fdr(est_fdr=target)
        eff=original.effect_df
        flags=eff["Final Parameter"]!=0
        if target==.05:
            for filename,want,idx in [("effects.tsv",eff,True),("intercepts.tsv",original.intercept_df,False)]:
                got=table(outputs/filename,idx)
                e=errors(want,got)
                if not np.allclose(want,got,rtol=2e-12,atol=2e-12,equal_nan=True):
                    raise ValueError("Original analysis of the fixed packaged posterior differs: "+filename)
                at05[filename]={"rows":len(want),"numeric_entries":int(want.size),"maximum_absolute_difference":max(e.values())}
            first=eff.copy()
        rg=eff[eff.index.get_level_values(1)=="RG"]
        if len(rg)==1:
            scoped[str(target)]={"credible":bool(rg.iloc[0]["Final Parameter"]!=0),"positive_selected_effect":bool(rg.iloc[0]["Final Parameter"]>0),
                                "posterior_inclusion_probability":float(rg.iloc[0]["Inclusion probability"])}
        else:
            scoped[str(target)]={"credible_effects":int(flags.sum())}
    return at05,scoped,first


def diagnostics(chains):
    selected=xr.concat([v.posterior[["alpha","beta"]].assign_coords(chain=[i]) for i,v in enumerate(chains)],dim="chain")
    rhat=az.rhat(selected,method="rank")
    ess=az.ess(selected,method="bulk")
    tail=az.ess(selected,method="tail")
    result={}
    for name in ("alpha","beta"):
        values=selected[name].values.reshape(len(chains),selected.sizes["draw"],-1)
        variable=(np.ptp(values,axis=(0,1))>0)
        arrays=[np.asarray(data[name]).reshape(-1)[variable] for data in (rhat,ess,tail)]
        if any(not np.isfinite(x).all() for x in arrays):
            raise ValueError("Nonfinite between-chain diagnostic for a varying parameter")
        result[name]={"varying_parameters":int(sum(variable)),"constant_parameters_excluded":int(sum(~variable)),
                      "max_rank_normalized_rhat":float(np.max(arrays[0])),"min_bulk_ess":float(np.min(arrays[1])),
                      "min_tail_ess":float(np.min(arrays[2]))}
    return result


def compare(root,packaged,case,previous_packaged=None,initial_original=None,extra_history=()):
    old=root/"original-complete"/case; second=root/"original-seed311"/case; dest=packaged/case/"results"
    run=json.loads((dest/"run.json").read_text())
    chains=[az.from_netcdf(str(d/"posterior.nc")) for d in [old,second,dest]]
    for obj in chains:
        if obj.posterior.sizes["draw"]!=15000 or obj.posterior.sizes["chain"]!=1:
            raise ValueError("Wrong sampling scope")
        if not np.array_equal(chains[0].observed_data["y"].values,obj.observed_data["y"].values):
            raise ValueError("Input observations differ")
    shared,reported,new_eff=fixed(chains[-1],run["reference_cell_type"],dest)
    comparisons=[]; flags=[]; usable_chains=[]
    for folder,chain,seed in zip([old,second,dest],chains,[117,311,117]):
        eff=table(folder/"effects.tsv",True)
        flags.append(eff["Final Parameter"]!=0)
        rg=eff[eff.index.get_level_values(1)=="RG"]
        item={"seed":seed,"path":"packaged" if folder==dest else "independent_original",
              "original_divergence_flags":int(chain.sample_stats.diverging.sum()),
              "acceptance_rate":float(chain.sample_stats.is_accepted.mean()),
              "credible_effects_at_0.05":int(flags[-1].sum())}
        if len(rg)==1:
            item["RG_credible_at_0.05"]=bool(rg.iloc[0]["Final Parameter"]!=0)
            item["RG_positive_selected_at_0.05"]=bool(rg.iloc[0]["Final Parameter"]>0)
        usable=item["acceptance_rate"]>0 and item["original_divergence_flags"]<15000
        status="requires-convergence-review" if usable else "unreportable"
        if folder==dest and run.get("inference_status",status)!=status:
            raise ValueError("Packaged inference status disagrees with the retained chain")
        item["inference_status"]=status
        if usable:
            usable_chains.append(chain)
        else:
            item["scientific_interpretation"]="withheld; technical outputs retained"
        comparisons.append(item)
    agreement=[int(np.count_nonzero(flag==flags[-1])) for flag in flags[:2]]
    if list(chains[0].posterior.data_vars)!=list(chains[-1].posterior.data_vars):
        raise ValueError("Original/posterior fields differ")
    stats={}
    for name,a in chains[0].posterior.data_vars.items():
        b=chains[-1].posterior[name]
        if a.dims!=b.dims or dict(a.sizes)!=dict(b.sizes) or any(not a.coords[dim].equals(b.coords[dim]) for dim in a.dims):
            raise ValueError("Posterior geometry differs: "+name)
        x=a.values;y=b.values
        if not np.isfinite(x).all() or not np.isfinite(y).all():
            raise ValueError("Nonfinite posterior values: "+name)
        stats[name]={"entries":int(x.size),"all_draws_identical":bool(np.array_equal(x,y)),
                     "max_absolute_posterior_mean_difference":float(np.abs(x.mean(axis=(0,1))-y.mean(axis=(0,1))).max())}
    previous={}
    if previous_packaged is not None:
        d=previous_packaged/case/"results"
        old_run=json.loads((d/"run.json").read_text())
        old_effects=table(d/"effects.tsv",True)
        previous["prior_packaged_seed117"]={"acceptance_rate":old_run["sampling"]["acceptance_rate"],
            "original_divergence_flags":old_run["sampling"]["divergences"],
            "credible_effects_at_0.05":int((old_effects["Final Parameter"]!=0).sum()),
            "0.05_credible_decisions_matching_final":int(((old_effects["Final Parameter"]!=0)==flags[-1]).sum())}
    for k,(prior,artifact) in enumerate(extra_history,1):
        folder=prior/case/"results"
        info=json.loads((folder/"run.json").read_text())
        prior_effects=table(folder/"effects.tsv",True)
        previous[f"additional_packaged_seed117_{k}"]={"jar_sha256":digest(artifact),
            "acceptance_rate":info["sampling"]["acceptance_rate"],"original_divergence_flags":info["sampling"]["divergences"],
            "credible_effects_at_0.05":int((prior_effects["Final Parameter"]!=0).sum()),
            "0.05_credible_decisions_matching_final":int(((prior_effects["Final Parameter"]!=0)==flags[-1]).sum())}
    if initial_original is not None:
        log=(initial_original/(case+".log")).read_text()
        match=re.search(r"Acceptance rate: ([0-9.]+)%",log)
        if not match or "NetCDF: Filter error" not in log:
            raise ValueError("Expected original writer failure with a completed sampling diagnostic")
        previous["initial_original_seed117"]={"acceptance_percent_reported_before_output_error":float(match[1]),
            "status":"sampling completed; original default NetCDF compression failed on a string coordinate; no fit admitted"}
    return {"samples":run["sample_count"],"cell_types":run["cell_type_count"],"contrasts":run["covariate_names"],
            "automatic_reference":run["reference_cell_type"],"zero_counts_replaced_by_original":run["zero_counts_replaced"],
            "original_draws":20000,"original_burnin":5000,"retained_per_chain":15000,"chains":comparisons,
            "additional_seed_matched_history":previous,
            "independent_0.05_credible_decisions_matching_packaged":agreement,"credible_decisions_compared":len(flags[-1]),
            "independent_original_117_vs_packaged_effect_summary_max_abs_by_column":errors(table(old/"effects.tsv",True),new_eff),
            "independent_original_117_vs_packaged_posterior_comparison":stats,
            "same_packaged_posterior_original_package_reread":shared,
            "packaged_inference_status":comparisons[-1]["inference_status"],
            "published_endpoint_reassessment_of_packaged_posterior":reported if comparisons[-1]["inference_status"]!="unreportable" else {"interpretation":"withheld"},
            "chains_eligible_for_between_chain_diagnostics":len(usable_chains),
            "between_chain_diagnostics_three_independent_executions":diagnostics(usable_chains) if len(usable_chains)>=2 else {"interpretation":"withheld"}}


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("root",type=Path)
    p.add_argument("packaged",type=Path)
    p.add_argument("jar",type=Path)
    p.add_argument("technical_receipt",type=Path)
    p.add_argument("--prior-packaged",type=Path)
    p.add_argument("--initial-original",type=Path)
    p.add_argument("--extra-history",type=Path,action="append",nargs=2,default=[],metavar=("FITS","JAR"))
    a=p.parse_args()
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore",message="invalid value encountered in divide",category=RuntimeWarning)
        report={"jar_sha256":digest(a.jar),"scCODA":"0.1.9","formula":"Condition","automatic_reference_absence":.05,
                "method":"Source-original seed 117, independent source-original seed 311 and separately invoked packaged seed 117; single CPU worker per chain, 10 leapfrog steps, initial step size .01, default adaptation. Raw draws can differ.",
                "fixed_posterior_check":"Original CAResult re-imports all saved groups from the packaged fit, re-prepares effects, and compares all numeric intercept/effect columns at FDR .05.",
                "source_divergence_definition":"Original HMC log_accept_ratio < -1000. The authors caution the spike-and-slab prior can produce many flags.",
                "fits":{n:compare(a.root,a.packaged,n,a.prior_packaged,a.initial_original,a.extra_history) for n in ("P046-sh4","P046-sh7","P225-all")}}
    a.technical_receipt.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
