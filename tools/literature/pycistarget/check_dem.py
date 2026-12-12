"""Check complete native DEM statistics against independent SciPy functions."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import ranksums, false_discovery_control
from scipy.special import ndtr


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def inspect(scores, members, run, correction, thresholds):
    sid = pd.read_csv(scores, sep="\t", dtype={"region_id": str}, keep_default_na=False, float_precision="round_trip")
    assert not sid.region_id.duplicated().any()
    sid = sid.set_index("region_id")
    membership = pd.read_csv(members, sep="\t", dtype=str, keep_default_na=False)
    observed = pd.read_csv(run / "statistics.tsv", sep="\t", dtype={"contrast":str, "motif":str}, keep_default_na=False)
    hits = pd.read_csv(run / "hits.tsv", sep="\t", dtype={"contrast":str, "motif":str, "region_id":str})
    groups = pd.read_csv(run / "groups.tsv",sep="\t",dtype=str,keep_default_na=False)
    result = {}
    for contrast, part in membership.groupby("contrast", sort=False):
        fg = list(dict.fromkeys(part[part.group=="foreground"].region_id))
        fgset = set(fg)
        bg = list(dict.fromkeys(part[part.group=="background"].region_id))
        for group,expected in (("foreground",fg),("background",bg)):
            actual = groups[(groups.contrast==contrast)&(groups.group==group)]
            assert actual.region_id.tolist()==expected
        x = sid.loc[fg].to_numpy(dtype=float, copy=True)
        y = sid.loc[bg].to_numpy(dtype=float, copy=True)
        mf,mb=x.mean(axis=0), y.mean(axis=0)
        effect = np.log2((mf+1e-12)/(mb+1e-12))
        z=np.empty(x.shape[1]);p=np.empty(x.shape[1])
        for first in range(0, x.shape[1],64):
            last=min(first+64,x.shape[1])
            z[first:last],p[first:last]=ranksums(x[:,first:last],y[:,first:last],axis=0,alternative="two-sided")
        # The original 1.0a2 implementation uses subtraction from the positive normal CDF.
        scipy_stable_p=p.copy()
        p=2*(1-ndtr(abs(z)))
        adjusted=false_discovery_control(p,method="bh") if correction=="bh" else np.minimum(1,len(p)*p)
        adj_thr,fc_thr,mf_thr,hit_thr=thresholds
        chosen=(adjusted<=adj_thr)&(effect>=fc_thr)&(mf>=mf_thr)
        rows=observed[observed.contrast==contrast].reset_index(drop=True)
        assert rows.motif.tolist()==sid.columns.tolist() and len(rows)==x.shape[1]
        assert (rows.n_fg==len(fg)).all() and (rows.n_bg==len(bg)).all()
        errors={}
        for key,want in [("mean_fg",mf),("mean_bg",mb),("log2fc",effect),("z",z),("p",p),("adjusted_p",adjusted)]:
            got=rows[key].to_numpy(dtype=float)
            np.testing.assert_allclose(got,want,rtol=2e-11,atol=2e-12,err_msg=key)
            errors[key]=float(np.max(np.abs(got-want)))
        assert np.array_equal(rows.selected.to_numpy(dtype=bool),chosen)
        hh=hits[hits.contrast==contrast]; counted=0
        for m in np.flatnonzero(chosen):
            match=x[:,m]>hit_thr
            sub=hh[hh.motif==sid.columns[m]]
            assert sub.region_id.tolist()==[fg[i] for i in np.flatnonzero(match)]
            np.testing.assert_array_equal(sub.score.to_numpy(dtype=float),x[match,m])
            assert int(rows.loc[m,"foreground_hit_count"])==int(match.sum())
            counted+=int(match.sum())
        assert counted==len(hh)
        result[contrast]=dict(n_fg=len(fg),n_bg=len(bg),shared_regions=len(fgset.intersection(bg)),motifs=len(rows),selected=int(chosen.sum()),
                              foreground_hits=counted,maximum_absolute_error=errors, largest_positive_tail_roundoff_vs_scipy_ranksums=float(np.max(abs(p-scipy_stable_p))))
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--scores",type=Path,required=True)
    ap.add_argument("--regions",type=Path,required=True)
    ap.add_argument("--run",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    ap.add_argument("--p-adjust",choices=["bh","bonferroni"],default="bh")
    ap.add_argument("--adjpval-thr",type=float,default=.05)
    ap.add_argument("--log2fc-thr",type=float,default=.5)
    ap.add_argument("--mean-fg-thr",type=float,default=0)
    ap.add_argument("--motif-hit-thr",type=float,default=3)
    args=ap.parse_args()
    result=inspect(args.scores,args.regions,args.run,args.p_adjust,[args.adjpval_thr,args.log2fc_thr,args.mean_fg_thr,args.motif_hit_thr])
    receipt=dict(status="PASS",scores_sha256=digest(args.scores),regions_sha256=digest(args.regions),
                 correction=args.p_adjust,contrasts=result)
    with args.out.open("x",encoding="utf-8") as f: json.dump(receipt,f,indent=2);f.write("\n")
    print(json.dumps(receipt))


if __name__=="__main__":
    main()
