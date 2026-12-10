"""Compare LTPI v1.0 quantitative updating and ATSA using the same binary moments.

Use the paper's Zenodo 14531633 LTPI-main.zip and a genuine binary run of its example.
Run 'prepare' once, then 'compare' on the packaged Java distribution.
"""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pandas as pd
from scipy.stats import norm, rankdata

SOURCE = "e12c6ffd3fd447c34643485395babdc0db564619"


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def table(path):
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def save(frame, path):
    frame.to_csv(path, sep="\t", index=False, na_rep="NA", float_format="%.17g")


def call(command, log, code=0):
    with open(log, "w") as handle:
        p = subprocess.run(list(map(str,command)), stdout=handle, stderr=subprocess.STDOUT,
                           env=dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", NUMBA_NUM_THREADS="1"))
    if p.returncode != code:
        raise RuntimeError(str(command[:4]) + " exit " + str(p.returncode) + " (see " + str(log) + ")")


def prepare(a):
    w = a.work
    w.mkdir()
    for name in ("qinput.txt","genetic_covariance_con.txt","genetic_covariance_bin.txt"):
        shutil.copyfile(a.source/"example"/name, w/name)
    if a.frozen_receipt:
        prior = json.loads(a.frozen_receipt.read_text())["archived_example_binary_input"]
        (w/"binary.config_summary").write_bytes(prior["configuration_tsv"].encode())
        with gzip.open(w/"binary.ltpi_scores.gz","wb") as f:
            f.write(prior["sample_tsv"].encode())
    else:
        for ending in (".config_summary",".ltpi_scores.gz"):
            shutil.copyfile(str(a.binary_prefix)+ending,str(w/"binary")+ending)
    rng = np.random.RandomState(412)
    traits = ["Target"] + ["meas_"+str(i) for i in range(1,13)]
    z = rng.normal(size=(len(traits),42))
    g = np.corrcoef(z)*.47
    env = np.corrcoef(rng.normal(size=(len(traits),42)))*.53
    def matrix(filename, values, labels):
        save(pd.DataFrame(values,columns=labels),w/filename)
    matrix("gen.tsv",g,traits)
    matrix("env.tsv",env[::-1,::-1],traits[::-1])
    counts = 200
    iid = ["id%04d"%i for i in range(counts)]
    keys = [format(i%8,"03b") for i in range(counts)]
    moments = pd.DataFrame({"CONF":sorted(set(keys)), "EG":np.linspace(-.7,.9,8), "G_SE":np.linspace(.18,.78,8)})
    moments.loc[2,"G_SE"] = np.nan
    moments.loc[4,"EG"] = np.nan
    save(moments,w/"controlled.config_summary")
    save(moments.assign(G_SE=np.nan),w/"no-spread.config_summary")
    membership = pd.DataFrame({"IID":iid,"LTPI":np.zeros(counts),"CONF":keys}).iloc[::-1]
    save(membership,w/"controlled.ltpi_scores.gz")
    shutil.copyfile(w/"controlled.ltpi_scores.gz",w/"no-spread.ltpi_scores.gz")
    q = rng.normal(size=(counts,len(traits)-1))
    q[rng.uniform(size=q.shape)<.25] = np.nan
    q[0,:] = np.nan
    q[8,:] = q[16,:]
    ids = traits[1:]
    x = pd.DataFrame(q,columns=ids)[ids[::-1]]
    x.insert(0,"IID",iid)
    save(x,w/"quant.tsv")
    save(x.iloc[:1],w/"empty.tsv")
    save(pd.concat([x.iloc[:1],x]),w/"duplicated.tsv")
    bad = x.iloc[[1]].copy()
    bad.loc[:,"IID"] = "missing-in-binary"
    save(bad,w/"unmatched.tsv")
    matrix("indef.tsv",np.array([[.4,.45,-.6],[.45,.3,.1],[-.6,.1,.35]]),["Target","meas_1","meas_2"])
    save(x[["IID","meas_1","meas_2"]],w/"q2.tsv")
    repeated = np.full((3,3),.04)
    np.fill_diagonal(repeated,.4)
    matrix("repeated.tsv",repeated,["Target","meas_1","meas_2"])
    matrix("late.tsv",np.array([[.3,.8],[.8,.3]]),["target","first"])
    matrix("ties.tsv",[[.5,.2,-.2],[.2,.5,0],[-.2,0,.5]],["target","alpha","beta"])
    matrix("sub.tsv",[[.5,.2,.1],[.2,.5,0],[.1,0,.5]],["Target","Tar","other"])
    qcases = {
        "release":("qinput.txt","genetic_covariance_con.txt","binary",None,False),
        "release-rint":("qinput.txt","genetic_covariance_con.txt","binary",None,True),
        "mixed":("quant.tsv","gen.tsv","controlled",None,False),
        "mixed-env":("quant.tsv","gen.tsv","controlled","env.tsv",False),
        "mixed-env-rint":("quant.tsv","gen.tsv","controlled","env.tsv",True),
        "no-spread":("quant.tsv","gen.tsv","no-spread","env.tsv",True),
        "all-missing":("empty.tsv","gen.tsv","controlled",None,False),
        "negative-eigenvalue":("q2.tsv","indef.tsv","controlled",None,False),
        "repeated-eigenvalue":("q2.tsv","repeated.tsv","controlled",None,False)}
    scases = {
        "release-select":("genetic_covariance_bin.txt","trait_C",30,0),
        "release-saturation":("genetic_covariance_bin.txt","trait_C",30,.002),
        "release-nonselected":("genetic_covariance_bin.txt","trait_C",30,.5),
        "controlled-select":("gen.tsv","Target",10,0),
        "controlled-saturation":("gen.tsv","Target",10,.001),
        "late-grid":("late.tsv","target",2,0), "first-tie":("ties.tsv","target",2,0),
        "substring-bounded":("sub.tsv","Target",2,0)}
    designs = {"q":qcases,"s":scases}
    (w/"designs.json").write_text(json.dumps(designs))
    for op,cases in designs.items():
        for name, spec in cases.items():
            args = options(op,spec,w)
            call([a.python,a.source/"LTPI.py",*args,"--out",w/name],w/(name+".log"))
    print("verified original runs",len(qcases),len(scases))


def options(op,spec,w):
    if op == "s":
        g,pi,q,t = spec
        return ["--pick","--gencov",w/g,"--pi",pi,"--Q",str(q),"--r2",str(t)]
    x,g,b,e,r = spec
    return ["--con",w/x,"--gencov",w/g,"--bout",w/b] + (["--envcov",w/e] if e else []) + (["--rint"] if r else [])

def number(v):
    return float(v) if v not in ("","NA","NaN","nan") else np.nan


def max_difference(x, y):
    x, y = np.asarray(x,dtype=float), np.asarray(y,dtype=float)
    assert x.shape == y.shape and np.array_equal(np.isnan(x),np.isnan(y))
    assert not np.isinf(x).any() and not np.isinf(y).any()
    return float(np.max(np.abs(x[~np.isnan(x)]-y[~np.isnan(y)]),initial=0))


def quant_oracle(spec,w,historical_basis=False):
    xfile,gfile,bfile,efile,rint = spec
    x = table(w/xfile).set_index("IID").map(number).dropna(how="all")
    g = pd.read_csv(w/gfile,sep="\t",float_precision="round_trip")
    g.index = g.columns
    cols = [g.columns[0],*x.columns]
    g = g.loc[cols,cols].to_numpy()
    if efile:
        e = pd.read_csv(w/efile,sep="\t",float_precision="round_trip")
        e.index = e.columns
        e = e.loc[cols,cols].to_numpy()
    else:
        e = np.diag(1-np.diag(g))
    def repair(a):
        vals,vectors = (np.linalg.eig if historical_basis else np.linalg.eigh)(a)
        vals[vals<0] = 1e-9
        return (vectors*vals) @ vectors.T
    g,e = repair(g),repair(e)
    moments = table(w/(bfile+".config_summary")).set_index("CONF").map(number)
    moments["G_SE"] = moments.G_SE.fillna(moments.G_SE.mean())
    members = table(w/(bfile+".ltpi_scores.gz")).set_index("IID").CONF
    raw = []
    for ident,row in x.iterrows():
        p = moments.loc[members[ident]]
        o = np.nonzero(row.notna().to_numpy())[0]+1
        block = (g+e)[np.ix_(o,o)]
        raw.append(p.EG + (p.G_SE/np.sqrt(g[0,0])) * (g[0,o] @ np.linalg.solve(block,row.dropna().to_numpy())))
    raw = np.array(raw)
    score = raw
    if rint:
        ranks = rankdata(raw,method="average",nan_policy="omit")
        score = norm.ppf((ranks-.375)/(len(raw)+.25))
    return x.index,score,raw


def selection_oracle(spec,w,selection,shrinkage):
    gfile,target,limit,cutoff = spec
    g = pd.read_csv(w/gfile,sep="\t",float_precision="round_trip")
    g.index = g.columns
    g *= 1-shrinkage
    diag = g.to_numpy().trace() / len(g) * shrinkage/(1-shrinkage)
    g += np.eye(len(g))*diag
    chosen = []
    results = []
    for trait in selection:
        chosen.append(trait)
        o = g.loc[chosen,chosen].to_numpy()
        cross = g.loc[chosen,target].to_numpy()
        explained = cross @ np.linalg.pinv(o) @ cross / g.loc[target,target]
        results.append((explained,np.log10(np.linalg.cond(o))))
    return np.array(results).reshape((-1,2))


def compare(a):
    w = a.work
    a.out.mkdir()
    d = json.loads((w/"designs.json").read_text())
    cases = {}
    for op,designs in d.items():
        for name,spec in designs.items():
            args = options(op,spec,w)
            if op == "s": args.remove("--pick")
            dst = a.out/name
            call(["java","-jar",a.jar,"ltpi","select" if op=="s" else "quantitative",
                  *args,"--out",dst],a.out/(name+".log"))
            if op == "q":
                observed = table(dst/"ltpi_scores.tsv")
                gold = table(w/(name+".ltpi_scores.gz"))
                assert observed.columns.equals(gold.columns)
                assert observed.IID.equals(gold.IID) and observed.CONF.equals(gold.CONF)
                i,oracle,raw = quant_oracle(spec,w)
                assert observed.IID.tolist() == i.tolist()
                y = observed.LTPI.map(number).to_numpy(dtype=float)
                source_error = max_difference(y,gold.LTPI.map(number))
                oracle_error = max_difference(y,oracle)
                if spec[-1]:
                    source_error = max(source_error,max_difference(observed.obs_LTPI.map(number),gold.obs_LTPI.map(number)))
                    oracle_error = max(oracle_error,max_difference(observed.obs_LTPI.map(number),raw))
                source_boundary = name == "repeated-eigenvalue"
                historical_oracle_error = None
                if source_boundary:
                    _,historical,_ = quant_oracle(spec,w,historical_basis=True)
                    historical_oracle_error = max_difference(historical,gold.LTPI.map(number))
                    assert historical_oracle_error < 1e-10 and source_error > .01 and oracle_error < 1e-10
                    assert "nonorthogonal" in (dst/"WARNINGS.md").read_text()
                else:
                    assert max(source_error,oracle_error)<1e-10, (name,source_error,oracle_error)
                cases[name] = dict(rows=len(y), finite=int(np.isfinite(y).sum()), unavailable=int(np.isnan(y).sum()),
                                   observed_raw_and_rank=bool(spec[-1]), sample_ids_and_configurations_exact=True,
                                   source_max_abs=source_error, analytic_max_abs=oracle_error,
                                   source_eigenbasis_boundary=source_boundary, historical_basis_vs_original_max_abs=historical_oracle_error)
            else:
                selected = (dst/"selected_traits.txt").read_text().splitlines()
                summary = table(dst/"r2_summary.tsv")
                value = float((dst/"shrinkage_value.txt").read_text())
                expected_file = w/(name+".selected_traits")
                if expected_file.exists():
                    assert selected == expected_file.read_text().splitlines()
                    assert value == float((w/(name+".shrinkage_value")).read_text())
                    gold = table(w/(name+".r2_summary"))
                    assert gold.TID.equals(summary.TID)
                    err = max_difference(summary[["R2","COND"]],gold[["R2","COND"]])
                else:
                    assert selected == [spec[1]] and summary.empty
                    err = 0
                oracle = selection_oracle(spec,w,selected[1:],value)
                independent = max_difference(summary[["R2","COND"]],oracle)
                assert max(err,independent)<1e-10,(name,err,independent)
                cases[name] = dict(auxiliaries=len(summary),target=selected[0],shrinkage=value,
                                   ordered_selection_exact=True,upstream_wrote_selection=expected_file.exists(),
                                   source_max_abs=err,analytic_max_abs=independent)
    failure = {}
    for case,file,marker in [("duplicate-IID","duplicated.tsv","Duplicate quantitative IID"),
                             ("missing-BOUT-IID","unmatched.tsv","IID missing from binary")]:
        dst = a.out/case
        call(["java","-jar",a.jar,"ltpi","quantitative","--gencov",w/"gen.tsv","--con",w/file,
              "--bout",w/"controlled","--out",dst],a.out/(case+".log"),2)
        assert marker in (dst/"WARNINGS.md").read_text() and not (dst/"ltpi_scores.tsv").exists()
        failure[case] = 2
    g = pd.read_csv(w/"gen.tsv",sep="\t",float_precision="round_trip")
    roundoff = float(np.max(np.abs(g.to_numpy()-g.to_numpy().T)))
    assert 0 < roundoff < 1e-14
    g.iloc[1,0] += .01
    bad = a.out/"materially-asymmetric.tsv"
    save(g,bad)
    dst = a.out/"materially-asymmetric"
    call(["java","-jar",a.jar,"ltpi","select","--gencov",bad,"--pi","Target","--out",dst],
         a.out/"materially-asymmetric.log",2)
    assert "Expected symmetric covariance" in (dst/"WARNINGS.md").read_text() and not (dst/"r2_summary.tsv").exists()
    failure["materially-asymmetric"] = 2
    receipt = dict(status="PASS", source_commit=SOURCE, measured_input_max_mirror_roundoff=roundoff, archive_doi="10.5281/zenodo.14531633",
                   archive_md5="b55f29137a2a6be15cdf8b78d6933e12", jar_sha256=sha(a.jar),
                   release_example_binary_configuration_sha256=sha(w/"binary.config_summary"),
                   archived_example_binary_input=dict(configuration_tsv=(w/"binary.config_summary").read_text(),
                       sample_tsv=gzip.decompress((w/"binary.ltpi_scores.gz").read_bytes()).decode(),
                       source="Seven simulated binary rows in the authors' released example; upstream GHK moments reused for all comparisons."),
                   source_module_sha256={str(p.relative_to(a.source)):sha(p) for p in
                       [a.source/"LTPI.py", *sorted((a.source/"framework").glob("*.py"))]},
                   quantitative_cases=len(d["q"]),selection_cases=len(d["s"]),cases=cases,
                   native_failure_controls=failure,maximum_original_absolute_difference_excluding_eigenbasis_boundary=max(
                       c["source_max_abs"] for k,c in cases.items() if k!="repeated-eigenvalue"),
                   maximum_analytic_absolute_difference=max(c["analytic_max_abs"] for c in cases.values()))
    f = a.out/"NATIVE-QUALIFICATION.json"
    f.write_text(json.dumps(receipt,indent=2,sort_keys=True,allow_nan=False)+"\n")
    print("PASS",sha(f),receipt["maximum_original_absolute_difference_excluding_eigenbasis_boundary"],receipt["maximum_analytic_absolute_difference"])


if __name__=="__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["prepare","compare"])
    p.add_argument("--work",type=Path,required=True)
    p.add_argument("--source",type=Path,required=True)
    p.add_argument("--binary-prefix",type=Path)
    p.add_argument("--frozen-receipt",type=Path,help="Restore the seven simulated source-example binary rows for an exact replay.")
    p.add_argument("--python",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--jar",type=Path)
    args = p.parse_args()
    (prepare if args.action=="prepare" else compare)(args)
