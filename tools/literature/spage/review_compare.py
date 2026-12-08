"""Verify spatial gene accuracy and leave-one-gene-out predictions against independent SciPy and SpaGE."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd
from scipy import stats

def digest(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for block in iter(lambda:f.read(1048576),b""):h.update(block)
    return h.hexdigest()

def read(path):
    return pd.read_csv(path,sep="\t",index_col=0,float_precision="round_trip")

def cross_build(root):
    old=root/"package";new=root/"package-qualified"
    tables=sorted(new.rglob("*.tsv"));changes=[]
    for f in tables:
        baseline=old/f.relative_to(new)
        if digest(f)==digest(baseline):continue
        assert f.name=="alignment.tsv"
        x=pd.read_csv(baseline,sep="\t",dtype=str);y=pd.read_csv(f,sep="\t",dtype=str)
        assert y[list(x.columns)].equals(x)
        assert set(y.columns)-set(x.columns)=={"reference_solver","spatial_solver"}
        changes.append(f.relative_to(new).as_posix())
    return dict(scientific_tables=len(tables),identical_scientific_tables=len(tables)-len(changes),
                alignment_tables_with_matching_original_fields=len(changes),alignment_added_columns=["reference_solver","spatial_solver"])

def check(root,jar,expected,release=False):
    assert digest(jar)==expected
    out=root/("package-qualified" if release else "package");out.mkdir(exist_ok=True)
    def run(op,paths,destination):
        args=["java","-Xmx3g","-jar",str(jar),"spage",op]
        for key,value in paths.items():args+=["--"+key,str(value)]
        result=subprocess.run(args+["--out",str(destination)],capture_output=True,text=True)
        if result.returncode:raise ValueError((op,result.returncode,result.stderr[-1000:],result.stdout[-600:]))
    profiles={}
    for scale in ["primary","compact"]:
        for analysis in sorted((root/scale).iterdir()):
            name=analysis.name;source=json.loads((analysis/"source.json").read_text())
            inputs=root/"panels"/name if scale=="primary" else analysis
            ref=inputs/"rna.tsv.gz";spatial=inputs/"spatial.tsv.gz";measured=read(spatial)
            prediction_source=analysis/"direct.tsv.gz"
            if (analysis/"author-benchmark.tsv.gz").exists():prediction_source=analysis/"author-benchmark.tsv.gz"
            spearman=read(analysis/"scipy.tsv")["spearman"]
            dest=out/scale/name;dest.mkdir(parents=True,exist_ok=True)
            run("evaluate",dict(measured=spatial,predictions=prediction_source),dest/"evaluate")
            actual=read(dest/"evaluate/gene-accuracy.tsv")
            assert list(spearman.index)==list(actual.index) and np.array_equal(actual["status"]=="OK",np.isfinite(spearman))
            np.testing.assert_allclose(spearman.values,actual.spearman,rtol=0,atol=1e-13)
            assert (actual.complete_pairs==source["spatial_cells"]).all()
            summ=pd.read_csv(dest/"evaluate/summary.tsv",sep="\t",float_precision="round_trip").iloc[0]
            assert summ["cells"]==source["spatial_cells"] and summ.defined_genes==source["finite_scipy_correlations"] and summ.undefined_genes==source["undefined_genes"]
            assert abs(summ.median_spearman_defined-source["median"])<1e-13
            assert np.isnan(summ.median_spearman_all)==(source["undefined_genes"]>0)
            record=dict(source,accuracy_comparisons=len(actual),maximum_scipy_error=float(np.abs(spearman.values-actual.spearman).max()),
                        measured_gene_cell_pairs=int(actual.complete_pairs.sum()))
            if scale=="compact":
                run("leave-one-out",{"reference":ref,"spatial":spatial,"genes":inputs/"targets.txt","n-pv":source["n_pv"]},dest/"leave-one-out")
                direct=read(analysis/"direct.tsv.gz");native=read(dest/"leave-one-out/predictions.tsv")
                assert list(native.index)==list(direct.index) and list(native.columns)==list(direct.columns)
                delta=np.abs(native.values-direct.values)
                assert np.array_equal(np.isfinite(native),np.isfinite(direct))
                run("evaluate",dict(measured=spatial,predictions=dest/"leave-one-out/predictions.tsv"),dest/"native-evaluation")
                native_eval=read(dest/"native-evaluation/gene-accuracy.tsv")
                oracle=np.array([stats.spearmanr(measured[g],native[g])[0] for g in native])
                np.testing.assert_allclose(oracle,native_eval.spearman,atol=1e-13,rtol=0)
                record.update(native_predictions=delta.size,max_source_expression_error=float(np.nanmax(delta)),
                              native_source_cells_with_error_over_1e_7=int(np.sum(delta>1e-7)),
                              max_native_source_gene_rho_difference=float(np.nanmax(np.abs(native_eval.spearman.values-spearman.values))),
                              max_native_rho_scipy_error=float(np.nanmax(np.abs(native_eval.spearman.values-oracle))))
            profiles[scale+"/"+name]=record
    compact=[r for k,r in profiles.items() if k.startswith("compact/")]
    assert len(profiles)==12 and len(compact)==6
    record=dict(status="PASS",jar_sha256=expected,taxon="Mus musculus",source_commit="edd0fb7086eca791c6589020893eb4f034b195c7",
                scipy_version=__import__('scipy').__version__,source_archive_md5="891426762915829766dfafd341bf13c3",profiles=profiles,
                accuracy_comparisons=sum(x["accuracy_comparisons"] for x in profiles.values()),
                tested_gene_cell_pairs=sum(x["measured_gene_cell_pairs"] for x in profiles.values()),
                expression_comparisons=sum(x["native_predictions"] for x in compact),
                native_source_expression_outside_1e_7=sum(x["native_source_cells_with_error_over_1e_7"] for x in compact),
                boundary="Each held-out gene was removed from the spatial alignment before fitting. The measured-gene correlation quantifies held-out accuracy. Genes absent from the spatial assay lack this direct outcome.")
    if record["native_source_expression_outside_1e_7"]:record["status"]="PASS_WITH_PREDICTION_DIFFERENCES"
    if release:
        prior=json.loads((root/"REVIEW-COMPARISON.json").read_bytes())
        record.update(prior_jar_sha256=prior["jar_sha256"],**cross_build(root))
    dest="REVIEW-RELEASE.json" if release else "REVIEW-COMPARISON.json"
    (root/dest).write_text(json.dumps(record,indent=2)+"\n")
    print({k:v for k,v in record.items() if k!="profiles"},flush=True)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256");p.add_argument("--release",action="store_true");a=p.parse_args()
    check(a.root.resolve(),a.jar.resolve(),a.sha256,a.release)
