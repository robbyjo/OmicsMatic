"""Verify exact imported source and P009 numerical versions without changing any shared runtime."""
from pathlib import Path
import ast
import hashlib
import json
import os
import shutil
import subprocess
import sys
from original_qualify import sha,save

def main(d):
    refs=json.loads((d/"ORIGINAL-REFERENCES.json").read_text());prefix=Path.home()/".local/opt/omicsmatic/tissue"
    dependency_check="""import importlib.metadata as m,json,sys
from tissue import main,downstream,__version__
print(json.dumps(dict(interpreter=sys.version.split()[0],source_version=__version__,versions={n:m.version(n) for n in ['numpy','pandas','scipy','scikit-learn','anndata','squidpy','scanpy','numba','dask','xarray','matplotlib','statsmodels','umap-learn','h5py']})))"""
    modules={};runtime={}
    for v,start in [("p009",d/"paper/tissue"),("1.0.1",d/"wheel/tissue")]:
        install=prefix/v/"tissue"
        if not (install.parent/"UPSTREAM-LICENSE.txt").exists():shutil.copyfile(d/"source/LICENSE",install.parent/"UPSTREAM-LICENSE.txt")
        modules[v]={}
        for name in ["main.py","downstream.py","__init__.py","SpaGE/main.py","SpaGE/principal_vectors.py","SpaGE/dimensionality_reduction.py"]:
            assert sha(install/name)==sha(start/name);modules[v][name]=sha(install/name)
        env=dict(os.environ,PYTHONPATH=str(install.parent),PYTHONDONTWRITEBYTECODE="1",MPLBACKEND="Agg",OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
        text=subprocess.check_output([prefix/"runtime/bin/python","-c",dependency_check],env=env,text=True);runtime[v]=json.loads(text.splitlines()[-1])
    numerical=runtime["p009"]["versions"];assert numerical==runtime["1.0.1"]["versions"]
    spec=(d/"paper/requirements.txt").read_text().splitlines()
    selected={p:q for p,q in numerical.items() if (p+"="+q) in spec}
    assert set(["numpy","pandas","scipy","scikit-learn","anndata","squidpy","scanpy","numba","dask","xarray","matplotlib","statsmodels","umap-learn"])<=set(selected)
    # Check the exact functions used by the paper against the MIT upstream repository.
    original=d/"source";curated={}
    for mod,commit in [("main.py","836902a778179b0a8ffe49f6cbefbb1451dfd9a8"),("downstream.py","1c2fd01c19521e06af34397eef4d33fd0afb42d6")]:
        before=subprocess.check_output(["git","-C",original,"show",commit+":tissue/"+mod],text=True)
        after=(d/"paper/tissue"/mod).read_text()
        def funcs(text):return {f.name:ast.dump(f,include_attributes=False) for f in ast.parse(text).body if isinstance(f,ast.FunctionDef)}
        b,a=funcs(before),funcs(after);curated[mod]=dict(upstream=commit,equal=sorted(n for n in a if a[n]==b.get(n)),different=sorted(n for n in a if a[n]!=b.get(n)))
    assert {"conformalize_spatial_uncertainty","conformalize_prediction_interval","get_grouping","build_calibration_scores"}<=set(curated["main.py"]["equal"])
    assert "multiple_imputation_ttest" in curated["downstream.py"]["equal"]
    save(d/"ORIGINAL-RUNTIME.json",dict(status="PASS",source_module_hashes=modules,releases=runtime,study_environment_matching_numerical_versions=selected,
        study_requested_python="3.8.13",actual_python=runtime["p009"]["interpreter"],method_git_commit=refs["method_commit"],
        study_git_commit=refs["p009_source_commit"],source_function_comparison=curated,
        licenses="The publication source and PyPI distribution are MIT. The separate clock repository has no declared repository-wide software license; restore its identified revisions from the authors."))
if __name__=="__main__":main(Path(sys.argv[1]))
