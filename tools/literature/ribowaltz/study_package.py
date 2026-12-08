"""Compare four P001 re-estimation profiles and empirical downstream placement against the original study."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import pandas as pd


def read(path):
    return pd.read_csv(path,sep="\t",low_memory=False)


def compare(a,b,keys):
    assert set(a.columns)<=set(b.columns)
    a=a.sort_values(keys,kind="stable").reset_index(drop=True)
    b=b.sort_values(keys,kind="stable").reset_index(drop=True)
    assert len(a)==len(b)
    stats={}
    for c in a:
        left,right=a[c],b[c]
        if pd.api.types.is_numeric_dtype(left):
            assert np.array_equal(left.isna(),right.isna()),c
            diff=float((left-right).abs().max()) if left.notna().any() else 0.
            assert diff<1e-10,(c,diff)
            stats[c]=diff
        else:assert left.fillna("__NA__").astype(str).equals(right.fillna("__NA__").astype(str)),c
    return dict(rows=len(a),column_count=len(a.columns),maximum_absolute_differences=stats)


def check(stage,jar,digest):
    assert hashlib.sha256(jar.read_bytes()).hexdigest()==digest
    work=stage/"analysis"
    digit=read(work/"published-offsets.tsv")
    out={}
    tables={"offsets":["sample","length"],"sites":["sample","transcript","end5","end3"],
            "frames":["sample","length","region","frame"],"region-frames":["sample","region","frame"]}
    for mode in ("figure","periodicity","figure-5end","figure-3end"):
        results={}
        for impl in (("profile","original") if mode in ("figure","periodicity") else ("profile",)):
            results[impl]={}
            for table,keys in tables.items():
                a=read(work/("direct-"+mode)/(table+".tsv"))
                b=read(work/(impl+"-"+mode)/(table+".tsv"))
                results[impl][table]=compare(a,b,keys)
                if table=="sites" and impl=="profile":
                    assert (b.asite==b.psite+3).all() and (b.esite==b.psite-3).all()
                    results["retained_sites_by_sample"]={k:int(v) for k,v in b.groupby("sample").size().items()}
                if table=="offsets" and impl=="profile":
                    joined=digit.merge(b,on=["sample","length"])
                    results["printed_offset_agreement"]={
                        "comparable_cells":len(joined),
                        "matched":int((joined.corrected_from_5==joined.corrected_offset_from_5).sum()),
                        "per_sample":[dict(sample=k,widths=g.length.tolist(),published=g.corrected_from_5.tolist(),
                            recalculated=g.corrected_offset_from_5.tolist()) for k,g in joined.groupby("sample")]}
                if table=="region-frames" and impl=="profile":
                    filt=b[(b.region=="CDS")&(b.frame==0)]
                    results["CDS_frame_zero_percent"]={r["sample"]:r["scaled_count"] for _,r in filt.iterrows()}
        out[mode]=results
    offsets=digit.rename(columns={"corrected_from_5":"corrected_offset_from_5","corrected_from_3":"corrected_offset_from_3"})
    offsets=offsets[["sample","length","corrected_offset_from_5","corrected_offset_from_3"]]
    offsets.to_csv(work/"apply-offsets.tsv",sep="\t",index=False)
    dest=work/"apply-published"
    if not dest.exists():
        subprocess.run(["java","-Xmx4g","-jar",str(jar),"ribowaltz","apply","--reads",str(work/"reads.tsv.gz"),
            "--annotation",str(work/"annotation.tsv"),"--offsets",str(work/"apply-offsets.tsv"),"--length-filter","custom",
            "--min-length","27","--max-length","31","--out",str(dest)],check=True)
    assigned=read(dest/"sites.tsv")
    j=assigned.merge(offsets,on=["sample","length"],validate="many_to_one")
    assert len(j)==len(assigned) and (j.psite==j.end5+j.corrected_offset_from_5).all() and (j.asite==j.psite+3).all()
    # The source's downstream codon indices use position zero for the start codon.
    ann=read(work/"annotation.tsv")
    last=np.array((ann.l_utr5+ann.l_cds+ann.l_utr3)//3)
    origins=pd.Series(np.r_[0,np.cumsum(last[:-1])],index=ann.transcript)
    study={}
    for sample,g in j.groupby("sample"):
        full=np.load(work/(sample+".codon-counts.npy"))
        assert len(full)==last.sum()
        shifts={}
        for name,col in (("A_site","asite"),("P_site_control","psite"),("E_site_control","esite")):
            txcodon=(g[col]-1)//3
            assert ((txcodon>=0)&(txcodon<g.transcript.map(pd.Series(last,index=ann.transcript)))).all()
            idx=g.transcript.map(origins).to_numpy()+txcodon.to_numpy()
            binc=np.bincount(idx,minlength=len(full))
            observed=int((full[idx]>0).sum())
            shifts[name]=dict(footprints_at_deposited_positive_codon=observed,all_footprints=len(idx),
                        fraction=observed/len(idx),codon_count_pearson_all=float(np.corrcoef(full,binc)[0,1]))
        study[sample]=shifts
    (stage/"STUDY-PACKAGE.json").write_text(json.dumps(dict(status="PASS_WITH_STUDY_LIMITS",jar_sha256=digest,
        upstream_comparator="riboWaltz 2.0 d28b561c97b5fb24a123fc06cd52f9a9b87920e4; authors did not specify the installed release.",
        profiles=out,published_offset_apply=dict(site_rows=len(j),all_source_offset_and_A_site_arithmetic_exact=True,downstream=study),
        scope="Four original library prefixes; paper supplied all A-site codon counts and the P-site offset graphic but no per-read assignments or original offset parameter files. Same-library correlations and occupied codons are descriptive consistency checks; P/E shifts are reference controls."),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("stage",type=Path);p.add_argument("jar",type=Path);p.add_argument("sha256")
    a=p.parse_args();check(a.stage,a.jar,a.sha256)
