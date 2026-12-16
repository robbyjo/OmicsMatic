/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Run only the original, study-pinned cluster and cell QC operations. */
final class ScAutoQcRuntime {
    private ScAutoQcRuntime() {}
    static final String PIPELINE = "7c69b914c92da02014a6208cc21a9baa53b8946f04362be7857933e6e5e065df";
    static final String CODE = """
            import csv, hashlib, os, sys, warnings
            from pathlib import Path
            from importlib.metadata import version
            for name in ['OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','NUMBA_NUM_THREADS']:
                os.environ[name] = '1'
            os.environ['MPLBACKEND'] = 'Agg'
            try:
                if version('sctk') != '0.1.1':
                    raise ImportError('Requires the Teichlab sctk 0.1.1 release')
                if version('pandas') != '1.4.4' or version('scanpy') != '1.9.1':
                    raise ImportError('Use pandas 1.4.4 and Scanpy 1.9.1 for the legacy SCTK cluster vote')
                from sctk import _pipeline as qc
                import numpy as np
                import pandas as pd
                import anndata
                versions = [(key,version(key)) for key in (
                    'sctk','numpy','pandas','scipy','scanpy','scikit-learn','anndata',
                    'numba','umap-learn','leidenalg','igraph')]
            except Exception as ex:
                print('Install the pinned environment in docs/scautoqc.md.', str(ex))
                sys.exit(3)
            if hashlib.sha256(Path(qc.__file__).read_bytes()).hexdigest() != sys.argv[1]:
                raise RuntimeError('Unexpected SCTK source. Restore the unmodified v0.1.1 release.')
            with open('runtime.tsv','w',newline='',encoding='utf-8') as f:
                writer = csv.writer(f,delimiter='\\t')
                writer.writerow(['package','version'])
                writer.writerows(versions)
            data = pd.read_csv('metrics.tsv',sep='\\t',float_precision='round_trip',dtype=float)
            metrics = ['log1p_n_counts','log1p_n_genes','percent_mito','percent_ribo',
                       'percent_hb','percent_top50','percent_soup','percent_spliced']
            def classify(batch, df, writer):
                print('Sample',int(batch),flush=True)
                df = df.copy()
                df.index = df.index.astype(str)
                for col in ('n_counts','n_genes'):
                    df['log1p_'+col] = np.log1p(df[col])
                ad = anndata.AnnData(obs=df)
                with warnings.catch_warnings(record=True) as notes:
                    warnings.simplefilter('always')
                    qc.generate_qc_clusters(ad,metrics=metrics,res=.2)
                    flags = []
                    for cutoff in (20,50,80):
                        print('Mitochondrial ceiling',cutoff)
                        key = 'good_'+str(cutoff)
                        qc.find_good_qc_cluster(ad,metrics={
                           'n_counts': (1000,None,'log','min_only',.1),
                           'n_genes': (100,None,'log','min_only',.1),
                           'percent_mito': (.1,cutoff,'log','max_only',.1),
                           'percent_spliced': (50,97.5,'log','both',.1)
                        },threshold=.5,key_added=key)
                        flags.extend([key+'_fqo2',key])
                for note in notes:
                    print('SCTK warning:',note.message)
                calls = ad.obs[flags].astype(int).to_numpy()
                for i, ident in enumerate(ad.obs_names):
                    writer.writerow([ident,ad.obs.qc_cluster.iloc[i],
                         *map(float,ad.obsm['X_umap_qc'][i]),*calls[i]])
            with open('calls.tsv','w',newline='',encoding='utf-8') as f:
                writer = csv.writer(f,delimiter='\\t')
                writer.writerow(['row','cluster','umap1','umap2','cell_20','cluster_20',
                                 'cell_50','cluster_50','cell_80','cluster_80'])
                for batch,df in data.groupby('batch',sort=False):
                    classify(batch,df,writer)
            print('Completed SCTK classification')
            """;
}
