"""Direct PyPI HapNe operator, IBDLoader, fixed-knot likelihood and SciPy optimization controls.

The only injected input for four-arm measurements is the source arm table; the
actual release IBDLoader performs all bin selection, jackknifing and dispersion.
"""
import argparse,csv,json,warnings
from configparser import ConfigParser
from contextlib import nullcontext
from pathlib import Path
from unittest.mock import patch
import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar
from hapne.backend.IO import IBDLoader
from hapne.backend.HapNe import HapNe
from hapne.backend.StatsModel import IBDModel
from hapne.backend.DemographicHistory2StatsModelAdapter import DemographicHistory2StatsModelAdapter as History
from hapne.utils import get_regions

def save(path,names,records):
    with path.open("w") as f:
        w=csv.writer(f,delimiter="\t",lineterminator="\n");w.writerow(names);w.writerows(records)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cases",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    a=p.parse_args();a.out.mkdir()
    for case in json.loads(a.cases.read_text()):
        name=case["name"];dest=a.out/name;dest.mkdir()
        config=ConfigParser()
        config["CONFIG"]=dict(output_folder=str(dest),hist_files=case["hist"],population_name="qualification",
                              method="ibd",genome_build="grch37",nb_samples=str(case["samples"]),
                              filter_regions=str(case["filter"]),u_min=str(case["min"]/100),u_max=str(case["max"]/100),
                              segment_center_threshold_M=str(case.get("trim",0)/100))
        arms=pd.read_csv(case["regions"],sep="\t") if case.get("regions") else get_regions("grch37")
        resource=patch("hapne.backend.IO.get_regions",return_value=arms) if case.get("regions") else nullcontext()
        with resource: data=IBDLoader(config)
        n=case["samples"];empirical=case.get("dispersion","empirical")=="empirical"
        phi2=data.phi2 if empirical else np.ones_like(data.phi2)
        stat=IBDModel(2*n*(2*n-1)/2,data.region_length().reshape((-1,1)),phi2)
        t=np.array(case["t"],dtype=float);ne=np.array(case["ne"],dtype=float)
        # Use original methods with supplied knot positions, leaving the original automatic time-grid fit independent.
        estimator=HapNe.__new__(HapNe)
        estimator.times=t;estimator.u_quantile=.025;estimator.stats_model=stat;estimator.io=data
        estimator.n_min=100;estimator.n_max=1e9;estimator.nb_parameters=len(t)
        if case["op"]=="fit-constant":
            x=estimator.fit_constant();best=np.array([x]);t=np.array([0.])
            history=History(t,best);pred=stat.predict(data.bins,history); penalty=0
        elif case["op"]=="fit-history":
            loss=lambda x:-estimator.log_p(x,data.mu,case["sigma2"])
            # Bounded Powell and L-BFGS-B independently locate and verify a fixed-knot optimum.
            logne=np.log(ne);bounds=[(np.log(100),np.log(1e8)) for _ in ne]
            alt=minimize(loss,logne,method="Powell",bounds=bounds,options=dict(xtol=1e-9,ftol=1e-12))
            check=minimize(loss,alt.x,method="L-BFGS-B",bounds=bounds,options=dict(ftol=1e-15,gtol=1e-8))
            optimum=min((alt,check),key=lambda r:r.fun)
            best=np.exp(optimum.x);pred=estimator.predict(best)
            penalty=float(optimum.fun+stat.log_likelihood(data.mu,pred))
        else:
            best=ne
            if case.get("representation","intervals")=="exponential":
                pred=estimator.predict(best)
            else:pred=stat.predict(data.bins,History(t,best))
            penalty=0
            if "sigma2" in case:
                dt=np.diff(t);penalty=np.sum(dt*(1-np.exp(np.abs(np.diff(np.log(ne)))/dt))**2/(2*case["sigma2"]))
        residual=stat.residuals(data.mu,pred);like=stat.log_likelihood(data.mu,pred)
        save(dest/"history.tsv",["generation","ne_haploid"],zip(t,best))
        save(dest/"prediction.tsv",["region","left_M","right_M","observed","expected","phi2","residual"],
             [(arms.iloc[ix]["NAME"],data.bins[j],data.bins[j+1],int(data.mu[i,j]),pred[i,j],phi2[j],residual[i,j])
              for i,ix in enumerate(data.selected_regions) for j in range(len(data.bins)-1)])
        summary=dict(log_likelihood=float(like),penalty=float(penalty),loss=float(-like+penalty),
                     selected=data.selected_regions.tolist(),source_samples=n,bins=len(data.bins)-1,regions=len(data.selected_regions),
                     histogram_count=int(data.mu.sum()),independently_optimized=case["op"].startswith("fit"))
        (dest/"summary.json").write_text(json.dumps(summary,indent=2)+"\n")
        print(name,summary["regions"],summary["bins"],summary["histogram_count"],summary["loss"],flush=True)
if __name__=="__main__":main()
