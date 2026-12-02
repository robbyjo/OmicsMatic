"""Compare a packaged CLI with archived AutoComplete on the authors' simulated biobank."""
import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("java", "jar", "runtime", "reference", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    root = args.out.resolve()
    root.mkdir()
    ref = args.reference.resolve()
    runtime = args.runtime.resolve()
    py = str(runtime / "tools/python.exe")
    jar = args.jar.resolve()
    cli = [str(args.java), "-jar", str(jar), "autocomplete"]
    common = ["--id-column", "ID", "--epochs", "1", "--copy-mask", "0.5", "--threads", "1"]
    ds = root / "datasets" / "phenotypes"
    ds.mkdir(parents=True)
    shutil.copyfile(ref / "data.csv", ds / "data.csv")
    def run(cmd, name, code=0):
        with (root / (name + ".log")).open("w", encoding="utf8") as log:
            status = subprocess.run(list(map(str,cmd)), cwd=root, stdout=log, stderr=subprocess.STDOUT).returncode
        if status != code:
            raise RuntimeError("%s returned %d, expected %d. Read its log and WARNINGS.md." % (name, status, code))
    def seeded(script, seed, *opts):
        return [py, "-B", "-c", "import sys,runpy,numpy as np;np.random.seed("+str(seed)+");sys.argv=sys.argv[1:];runpy.run_path(sys.argv[0])", ref/script, *opts]
    run(seeded("phenotype_missingness_simulation.py",12345), "mask")
    train, target = ds / "data_fit.csv", ds / "data_test.csv"
    def direct(train, target, folder, seed, boot=False):
        folder.mkdir()
        run([py, "-B", runtime / "source/fit.py", train.as_posix(), "--impute_data_file", target.as_posix(),
             "--id_name", "ID", "--copymask_amount", "0.5", "--epochs", "1", "--lr", "0.1", "--num_torch_threads",
             "1", "--seed", seed, "--device", "cpu:0", "--save_imputed", "--save_model_path", (folder/"self.pth").as_posix(),
             "--output", (folder/"pred").as_posix(), *(["--bootstrap"] if boot else [])], "direct-"+folder.name)
        return folder/("pred_seed%d%s" % (seed, "_bootstrap" if boot else ""))
    raw = direct(train, target, root/"direct", 17)
    def packaged(name, *options, code=0):
        dest = root / name
        run([*cli, *options, "--out",dest], name, code)
        status = json.loads((dest/"analysis-status.json").read_text())
        assert status["exit"] == code and (dest/"WARNINGS.md").is_file()
        if code:
            assert not (dest/"results").exists() and not (dest/"imputed.csv").exists()
        return dest
    fit = packaged("single", "--runtime",runtime,"--input",train,"--target",target,"--seed","17",*common)
    draw = fit/"results/draw-001"
    native = packaged("native", "--model",draw/"model.omac","--input",target,"--id-column","ID")
    def table(path):
        return pd.read_csv(path).set_index("ID")
    obs = table(target)
    expected = table(raw)[obs.columns]
    assert (obs.shape == (100000,15) and len(table(train)) == 200000)
    def compare(path):
        result = table(path)
        assert result.index.equals(obs.index) and result.columns.equals(obs.columns) and np.isfinite(result.values).all()
        e = (result - expected).abs().values
        return result, float(e.max())
    actual, delta = compare(draw/"imputed.csv")
    reapplied, java_delta = compare(native/"imputed.csv")
    assert np.allclose(actual.values,expected.values,rtol=2e-14,atol=1e-14)
    assert np.allclose(reapplied.values,expected.values,rtol=2e-5,atol=3e-6)
    truth = table(ds/"data.csv").loc[obs.index, obs.columns]
    hidden = obs.isna() & truth.notna()
    masked = {}
    for col in obs.columns:
        keep = hidden[col]
        n = int(keep.sum())
        r = truth.loc[keep,col].corr(actual.loc[keep,col]) if n > 1 else np.nan
        masked[col] = {"deliberately_hidden": n, "r_squared": float(r*r) if np.isfinite(r) else None}
        assert n or not obs[col].isna().any(), "Upstream bootstrap scorer would not terminate on " + col
    run(seeded("bootstrap_r2_statistic.py",12345,ds/"data.csv","--simulated_data_file",target,"--imputed_data_file",
               draw/"imputed.csv","--num_bootstraps","100","--saveas",root/"score.csv"),"upstream-score")
    scores=pd.read_csv(root/"score.csv").set_index("pheno")
    for col,item in masked.items():
        for key,column in (("upstream_bootstrap_mean","estimates"),("upstream_bootstrap_sd","stderrs")):
            v=scores.at[col,column]
            item[key]=float(v) if np.isfinite(v) else None
    # Small mixed-trait cohort exercises ten independent participant bootstraps.
    small=root/"small.csv"
    table(train).iloc[:2048].to_csv(small)
    multi=packaged("multiple","--runtime",runtime,"--input",small,"--seed","0","--imputations","10",*common)
    per_draw=[]
    for i in range(10):
        pred=direct(small,small,root/("boot-%02d"%i),i,True)
        d=multi/("results/draw-%03d"%(i+1))
        values=table(d/"imputed.csv")
        match=table(pred)[values.columns]
        assert values.index.equals(match.index) and np.allclose(values,match,rtol=2e-14,atol=1e-14)
        per_draw.append(hashlib.sha256((d/"model.omac").read_bytes()).hexdigest())
    assert len(set(per_draw))==10
    # CSV string IDs, reordered traits, uncommon binary prevalence and error paths.
    labels=root/"labels.csv"
    with labels.open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["ID","continuous","binary"])
        for i in range(128):w.writerow(["%04d"%i, (i%27)*0.13, int(i%19!=0)])
    challenge=root/"challenge.csv"
    challenge.write_text('binary,ID,continuous\n,"00,7",2.50\n1,NA,\n0,0001,0.400\n',encoding="utf8")
    label_fit=packaged("labels","--runtime",runtime,"--input",labels,"--target",challenge,*common)
    model=label_fit/"results/draw-001/model.omac"
    label_apply=packaged("labels-java","--model",model,"--input",challenge,"--id-column","ID")
    for f in [label_fit/"results/draw-001/imputed.csv",label_apply/"imputed.csv"]:
        with f.open(newline="") as src: rows=list(csv.reader(src))
        assert rows[0]==["binary","ID","continuous"] and [r[1] for r in rows[1:]]==["00,7","NA","0001"]
        assert rows[1][2]=="2.50" and rows[3]==["0","0001","0.400"] and float(rows[1][0])>1
    neg={}
    def negative(name,code,*opts):
        dest=packaged(name,*opts,code=code)
        neg[name]=json.loads((dest/"analysis-status.json").read_text())["status"]
    negative("missing-runtime",3,"--input",labels,"--id-column","ID")
    negative("model-training-conflict",2,"--model",model,"--input",labels,"--id-column","ID","--epochs","1")
    for name,body in {"duplicate":"ID,continuous,binary\nx,1,\nx,2,1\n","nonfinite":"ID,continuous,binary\nx,inf,1\n",
                      "wrong-traits":"ID,continuous,wrong\nx,1,\n"}.items():
        f=root/(name+".csv");f.write_text(body)
        negative(name,2,"--model",model,"--input",f,"--id-column","ID")
    f=root/"constant.csv";f.write_text("ID,a,b\n1,1,0\n2,1,1\n3,1,0\n4,1,1\n5,1,0\n")
    negative("constant-fit",2,"--input",f,"--runtime",runtime,*common)
    bad=root/"truncated.omac";bad.write_bytes(model.read_bytes()[:-4])
    negative("truncated-model",2,"--model",bad,"--input",challenge,"--id-column","ID")
    report=dict(release="Zenodo 8243106",reference_sha256=hashlib.sha256((ref/"data.csv").read_bytes()).hexdigest(),
                packaged_jar_sha256=hashlib.sha256(jar.read_bytes()).hexdigest(),fit_rows=200000,target_rows=100000,
                traits=15,target_cells=int(obs.size),imputed_cells=int(obs.isna().sum().sum()),deliberately_hidden=int(hidden.sum().sum()),
                upstream_max_absolute_error=delta,native_max_absolute_error=java_delta,native_relative_tolerance=2e-5,native_absolute_tolerance=3e-6,
                seed=17,mask_seed=12345,epochs=1,masked_trait_scores=masked,upstream_score_resamples=100,
                separate_bootstrap_draws=len(per_draw),bootstrap_participants=2048,bootstrap_direct_comparisons=len(per_draw),
                negative_controls=neg,binary_score_above_one_verified=True)
    (root/"QUALIFICATION.json").write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
