"""Compare the two original implementations, Java and independent numerical calculations."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata


def table(path):
    return pd.read_csv(path, sep="\t", keep_default_na=False, float_precision="round_trip")


def metrics(score, y):
    """Mann–Whitney ROC and whole-threshold precision/recall trapezoids."""
    p = y.sum()
    auc = (rankdata(score)[y].sum() - p*(p+1)/2) / (p*(len(y)-p))
    order = np.argsort(-score, kind="stable")
    end = np.flatnonzero(np.r_[np.diff(score[order]) != 0, True])
    tp = np.cumsum(y[order])[end]
    r = np.r_[0, tp/p]
    prec = np.r_[1, tp/(end+1)]
    pr = np.sum(np.diff(r)*(prec[1:] + prec[:-1])/2)
    return auc, pr, pr - p/len(y), np.corrcoef(score,y)[0,1]


def linkmap(data, keys):
    result = {(a,b): None if str(v) in {"NA",".",""} else float(v)
              for a,b,v in data[[*keys,"weight"]].itertuples(index=False,name=None)}
    assert len(data) == len(result)
    return result


def checklinks(observed, expected):
    assert set(observed) == set(expected), (len(set(observed)-set(expected)),len(set(expected)-set(observed)))
    errors=[]
    for k,v in observed.items():
        w=expected[k]
        if v is None or w is None:
            assert v is w
        else:
            errors.append(abs(v-w))
    return max(errors,default=0)


def check(root, row, model):
    path = root/"analysis"/row.profile
    read = lambda f: (path/f).read_text().splitlines()
    ligands = read("ligands")
    pos = set(read("geneset"))
    universe = list(dict.fromkeys(read("geneset")+read("background")))
    y=np.array([x in pos for x in universe])
    values=[]
    ties=0
    for ligand in ligands:
        score=model.loc[universe,ligand].to_numpy()
        values.append(metrics(score,y))
        ties+=len(score)-len(np.unique(score))
    values=np.array(values)
    ranks=rankdata(-values[:,3],method="min")
    best=[ligand for ligand,r in zip(ligands,ranks) if r<=row.top_ligands]
    expected={}
    for ligand in best:
        s=model[ligand]
        cutoff=np.partition(s.to_numpy(),-250)[-250]
        hits=s[s.index.isin(pos)&(s>=cutoff)]
        if len(hits)==0:
            expected[(ligand,"NA")]=None
        expected.update({(ligand,k):float(v) for k,v in hits.items()})
    fields=["auroc","aupr","aupr_corrected","pearson"]
    errors,target_errors={},{}
    for key,prefix in [("historical","original-"),("release","release-"),("packaged","packaged/")]:
        a=table(path/(prefix+"activities.tsv")).set_index("test_ligand")
        assert a.index.is_unique and set(a.index)==set(ligands)
        errs=np.max(np.abs(a.loc[ligands,fields].to_numpy()-values),axis=0)
        assert np.all(errs<2e-12),(row.profile,key,errs)
        assert np.array_equal(a.loc[ligands,"rank"],ranks)
        errors[key]=dict(zip(fields,map(float,errs)))
        links=linkmap(table(path/(prefix+"target-links.tsv")),["ligand","target"])
        target_errors[key]=checklinks(links,expected)
    assert max(target_errors.values())<1e-12
    resp=table(path/"packaged/response.tsv").set_index("gene")
    assert resp.index.is_unique and set(resp.index)==set(universe)
    assert np.array_equal(resp.loc[universe,"positive"],y)
    out=dict(ligands=len(ligands),metrics=len(ligands)*4,response_genes=len(universe),
             repeated_model_scores=int(ties),target_rows=len(expected),
             missing_target_rows=sum(w is None for w in expected.values()),
             max_metric_differences=errors,max_target_weight_differences=target_errors)
    if row.profile=="HNSCC":
        receptors=set(read("receptors"))
        lr={(a,b) for a,b in table(path/"lr-network.tsv")[["from","to"]].itertuples(index=False,name=None)
            if a in best and b in receptors}
        e={k:v for k,v in linkmap(table(path/"weighted-lr.tsv"),["from","to"]).items() if k in lr}
        for f in ["original-receptor-links.tsv","packaged/receptor-links.tsv"]:
            assert checklinks(linkmap(table(path/f),["from","to"]),e)<1e-12
        out["weighted_receptor_rows"]=len(e)
    return out


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("stage",type=Path)
    ap.add_argument("jar",type=Path)
    opts=ap.parse_args()
    root=opts.stage
    cases={}
    for review in ["benchmark","hnscc"]:
        m=table(root/"analysis"/f"model-{review}.tsv.gz").set_index("target")
        for row in table(root/"analysis/profiles.tsv").itertuples(index=False):
            if (row.profile=="HNSCC")==(review=="hnscc"):
                cases[row.profile]=check(root,row,m)
    dig=hashlib.sha256()
    with opts.jar.open("rb") as f:
        for block in iter(lambda:f.read(1<<20),b""): dig.update(block)
    out={"status":"PASS","jar_sha256":dig.hexdigest(),"profiles":cases,"total_profiles":len(cases),
         "activity_rows":sum(c["ligands"] for c in cases.values()),"activity_values":sum(c["metrics"] for c in cases.values()),
         "target_links_including_missing":sum(c["target_rows"] for c in cases.values()),
         "response_memberships":sum(c["response_genes"] for c in cases.values()),
         "weighted_receptor_links":cases["HNSCC"]["weighted_receptor_rows"],"all_ranks_and_memberships_match":True}
    (root/"REVIEW-COMPARISON.json").write_text(json.dumps(out,indent=2)+"\n")
