"""Verify every expected count, residual, dispersion and optimized demographic history."""
import argparse,csv,json,math
from pathlib import Path

def read(path):
    with path.open() as f: return list(csv.DictReader(f,delimiter="\t"))

def test(a,b,tol,key):
    if not math.isclose(a,b,abs_tol=tol,rel_tol=tol): raise ValueError((key,a,b))

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--work",required=True,type=Path);root=p.parse_args().work
    runs=[]
    for c in json.loads((root/"cases.json").read_text()):
        name=c["name"];op=c["op"];j=root/"packaged"/name;s=root/"direct"/name
        at=s if op=="predict" else root/"fitted"/name
        py=read(at/"prediction.tsv");java=read(j/"predictions.tsv");assert len(py)==len(java)>0
        errors=dict(expected=0.,phi2=0.,residual=0.)
        for a,b in zip(py,java):
            assert a["region"]==b["region"] and all(float(a[k])==float(b[k]) for k in ["left_M","right_M","observed"])
            for k in errors:
                x=float(a[k]);y=float(b[k]);test(x,y,1e-7,(name,k));errors[k]=max(errors[k],abs(x-y))
        fixed=json.loads((at/"summary.json").read_text());independent=json.loads((s/"summary.json").read_text());js=read(j/"summary.tsv")[0]
        assert int(js["samples"])==c["samples"] and float(js["haplotype_pairs"])==2*c["samples"]*(2*c["samples"]-1)//2
        assert independent["regions"]==int(js["regions"]) and independent["bins"]==int(js["bins"])
        for jk,pk in (("quasi_log_likelihood","log_likelihood"),("penalty","penalty"),("penalized_loss","loss")):
            test(float(js[jk]),fixed[pk],1e-8,(name,jk))
        loss=float(js["penalized_loss"]);test(loss,independent["loss"],1e-7,(name,"optimized loss"))
        row=dict(case=name,operation=op,diploid_samples=c["samples"],selected_regions=independent["regions"],bins=independent["bins"],region_bins=len(java),observed=independent["histogram_count"],max_abs_error_at_identical_history=errors,java_loss=loss,source_loss=independent["loss"],independent_loss_abs_difference=abs(loss-independent["loss"]))
        if op!="predict":
            h=read(j/"history.tsv");d=read(s/"history.tsv");assert len(h)==len(d)>0
            row.update(source_ne=[float(r["ne_haploid"]) for r in d],java_ne=[float(r["ne_haploid"]) for r in h],generations=[float(r["generation"]) for r in h])
            for a,b in zip(h,d):
                assert float(a["generation"])==float(b["generation"])
                test(float(a["ne_haploid"]),float(b["ne_haploid"]),5e-4,(name,"independent fitted Ne"))
        runs.append(row)
    totals=dict(cases=len(runs),region_bins=sum(r["region_bins"] for r in runs),numeric_forward_values=sum(3*r["region_bins"] for r in runs),independent_fits=sum("java_ne" in r for r in runs),largest_fit_loss_abs_difference=max(r["independent_loss_abs_difference"] for r in runs),max_abs_error_at_identical_history={k:max(r["max_abs_error_at_identical_history"][k] for r in runs) for k in errors})
    receipt=dict(status="PASS",jar_sha256=(root/"packaged/jar.sha256").read_text().strip(),source="PyPI HapNe 1.20240807, 1c0d794ff6b733823a5cfce49ebdac039a0534a1",totals=totals,cases=runs,scope=["Predictions and fit diagnostics compared at identical parameters; separate independent optimization checks use original objective.","CEU and FIN have four measured arms each. Four P180 groups and two simulation controls cover 39 arms.","Fixed knots and regularization supplied. Automatic calibration and bootstrap run in upstream integration."])
    (root/"MODEL-COMPARISON.json").write_text(json.dumps(receipt,indent=2)+"\n");print(json.dumps(totals))

if __name__=="__main__":main()
