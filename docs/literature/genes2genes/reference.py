# SPDX-License-Identifier: GPL-3.0-or-later
"""Independent study-style check. Run from an empty working directory."""
import os
from pathlib import Path

for key in ('MPLCONFIGDIR','NUMBA_CACHE_DIR','XDG_CACHE_HOME'):
    os.environ[key] = str(Path.cwd() / key)
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key] = '1'
os.environ['MPLBACKEND'] = 'Agg'

import osqp
import numpy as np
import pandas as pd
import anndata
import scanpy as sc
from genes2genes import Main, ClusterUtils, VisualUtils

GENES = ['late','early','stable','bump','anchor']

def track(name, n, q):
    x = np.arange(n, dtype=np.float64)/(n-1)
    t = x**(1.4 if q else 0.9)
    noise = np.random.default_rng(824+q)
    a = np.column_stack([
        noise.poisson(1 + 28*(1-t if q else t)),
        noise.poisson(2 + 18*(t if q else 1-t)),
        noise.poisson(5+3*t),
        noise.poisson(3 + 29*np.exp(-30*(t-(.65 if q else .5))**2)),
        noise.poisson(75 if q else 2, n),
        noise.poisson(52+4*t), np.where(x<1.1/(n-1),800,0)])
    names = [f'cell{i}' for i in range(n)]
    df = pd.DataFrame(a, columns=GENES+['background','rare'], index=names)
    df = df.sample(frac=1,random_state=6)
    if q:
        df = df[df.columns[::-1]]
    df.to_csv(name+'.tsv',sep='\t',index_label='cell')
    pd.DataFrame({'cell':names,'pseudotime':t}).to_csv(name+'-time.tsv',sep='\t',index=False)
    adata = anndata.AnnData(a.astype(np.float64))
    adata.var_names = GENES + ['background','rare']
    adata.obs_names = names
    adata.obs['time'] = t
    sc.pp.filter_genes(adata, min_cells=3)
    sc.pp.normalize_per_cell(adata, 10000)
    sc.pp.log1p(adata)
    adata.to_df().to_csv(name+'-log.tsv',sep='\t',index_label='cell')
    return adata

def main():
    ref = track('reference',135,0)
    query = track('query',157,1)
    genes = GENES[::-1]
    pd.DataFrame({'gene':genes}).to_csv('genes.tsv',sep='\t',index=False)
    n = 14
    model = Main.RefQueryAligner(ref, query, genes, n)
    model.WEIGHT_BY_CELL_DENSITY = True
    model.WINDOW_SIZE = .1
    model.state_params = [.99,.1,.7]
    model.optimal_binning = True
    # The study's VisualUtils call uses optimal_binning=False when constructing these arrays.
    obj = VisualUtils.VisualUtils.__new__(VisualUtils.VisualUtils)
    _, model.opt_binning_S = obj.pseudotime2bin_celltypes(ref,n,optimal_binning=False)
    _, model.opt_binning_T = obj.pseudotime2bin_celltypes(query,n,optimal_binning=False)
    model.set_n_threads(1)
    model.align_all_pairs()
    stats = model.get_stat_df()
    stats['alignment'] = [model.results_map[g].alignment_str for g in stats.Gene]
    stats.to_csv('expected.tsv',sep='\t',index=False)
    average, path = ClusterUtils.get_cluster_average_alignments(model, genes)
    Path('expected.txt').write_text(average,encoding='ascii')
    rows = []
    for gene in genes:
        obj = model.results_map[gene]
        for name, series in zip(('reference','query'),(obj.S,obj.T)):
            for i,x in enumerate(series.time_points):
                rows.append((gene,name,i,x,series.cell_densities[i],series.intpl_means[i],series.intpl_stds[i]))
    pd.DataFrame(rows,columns=['gene','trajectory','point','pseudotime','density','mean','sd']).to_csv(
        'expected-trends.tsv',sep='\t',index=False)

if __name__=='__main__':
    main()
