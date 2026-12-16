"""Direct SCTK 0.1.1 calls on simulated QC metrics only. Requires the tested Python environment."""
import os
for var in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS'):
    os.environ[var] = "1"
os.environ["MPLBACKEND"] = "Agg"

import csv
import hashlib
from pathlib import Path
from importlib.metadata import version
import sys
import numpy as np
import pandas as pd
from anndata import AnnData
from sctk import _pipeline as qc


def simulate(rng, n):
    group = rng.choice(3, size=n, p=[.55, .25, .20])
    def sample(values, width):
        return rng.normal(np.array(values)[group], width)
    def pct(values, width):
        return sample(values, width).clip(.01, 99.9)
    return pd.DataFrame({
        "n_counts": np.rint(np.exp(sample([8.8,8,6.4],.41))),
        "n_genes": np.rint(np.exp(sample([7.0,6.3,4.6],.22))),
        "percent_mito": pct([6,32,73],3.8),
        "percent_ribo": pct([17,12,5],3.4),
        "percent_hb": pct([3,5,10],1.8),
        "percent_top50": pct([47,64,85],5),
        "percent_soup": pct([4,8,17],3.2),
        "percent_spliced": pct([83,69,43],6.5)
    })


def reference(directory):
    assert version('sctk') == "0.1.1"
    assert hashlib.sha256(Path(qc.__file__).read_bytes()).hexdigest() == "7c69b914c92da02014a6208cc21a9baa53b8946f04362be7857933e6e5e065df"
    frames, results = [], []
    for sample_name, seed, size in (("A",106,360),("B",321,240)):
        df = simulate(np.random.default_rng(seed),size)
        df.insert(0, 'cell', ['id%03d'%i for i in range(size)])
        df.insert(0, 'sample', sample_name)
        frames.append(df.copy())
        df.index = df['cell']
        df["log1p_n_counts"] = np.log1p(df["n_counts"])
        df["log1p_n_genes"] = np.log1p(df["n_genes"])
        ad = AnnData(obs=df)
        qc.generate_qc_clusters(ad, metrics=[
            "log1p_n_counts", "log1p_n_genes", "percent_mito", "percent_ribo",
            "percent_hb", "percent_top50", "percent_soup", "percent_spliced"], res=.2)
        for cutoff in (20,50,80):
            name = f"cluster_{cutoff}"
            qc.find_good_qc_cluster(ad,metrics={
                "n_counts": (1000,None,"log","min_only",.1),
                "n_genes": (100,None,"log","min_only",.1),
                "percent_mito": (.1,cutoff,"log","max_only",.1),
                "percent_spliced": (50,97.5,"log","both",.1)
            }, key_added=name)
            ad.obs.rename(columns={name+"_fqo2":f"cell_{cutoff}"},inplace=True)
        for k, field in (('cell','pass_auto_filter'),('cluster','good_qc_cluster')):
            ad.obs[field] = 100
            for cutoff in (80,50,20):
                ad.obs.loc[ad.obs[f"{k}_{cutoff}"],field] = cutoff
        ad.obs['umap1'] = ad.obsm['X_umap_qc'][:,0]
        ad.obs['umap2'] = ad.obsm['X_umap_qc'][:,1]
        results.append(ad.obs)
        print(sample_name, ad.obs['good_qc_cluster'].value_counts().to_dict(), flush=True)
    pd.concat(frames).sort_index(kind="stable").to_csv(directory/'input.tsv', sep='\t', index=False)
    pd.concat(results).to_csv(directory/'expected.tsv', sep='\t',index=False)
    (directory/'versions.tsv').write_text("".join(f"{name}\t{version(name)}\n" for name in
        ["sctk","numpy","pandas","scipy","scanpy","scikit-learn","anndata","numba","umap-learn","leidenalg","igraph"]))


if __name__=='__main__':
    directory = Path(sys.argv[1])
    directory.mkdir()
    reference(directory)
