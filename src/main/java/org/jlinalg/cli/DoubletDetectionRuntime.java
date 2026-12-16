/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** DoubletDetection 4.2, R045. Keep identifiers outside the provider process. */
final class DoubletDetectionRuntime {
    private DoubletDetectionRuntime() {}

    static final String CODE = """
            import hashlib, multiprocessing as mp, os, sys, warnings
            from importlib.metadata import version
            from pathlib import Path
            for key in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','NUMBA_NUM_THREADS'):
                os.environ[key] = '1'
            try:
                if version('doubletdetection') != '4.2' or version('phenograph') != '1.5.7':
                    raise ImportError('Require doubletdetection==4.2 and phenograph==1.5.7')
                import numpy as np
                from scipy.sparse import csr_matrix
                import doubletdetection as dd, phenograph
                source = Path(dd.__file__).with_name('doubletdetection.py')
                sha = hashlib.sha256(source.read_bytes()).hexdigest()
                if sha != 'af2fb326db294c726d7de7cf0eb67d4ac21ad58be2a51c949f34de6797981c12':
                    raise ImportError('Install the original DoubletDetection 4.2 wheel')
                prefix, suffix = {'win32': ('', '.exe'), 'linux': ('linux-', ''), 'darwin': ('','')}.get(sys.platform, (None, None))
                if prefix is None: raise ImportError('Use a supported PhenoGraph platform')
                for tool in ['convert','community','hierarchy']:
                    file = Path(phenograph.__file__).parent/'louvain'/(prefix + tool + suffix)
                    if not file.is_file() or not os.access(file, os.X_OK):
                        raise ImportError('Install a runnable PhenoGraph Louvain binary for ' + tool)
                with open('versions.tsv','w',encoding='utf8') as log:
                    print('provider','version',sep='\\t',file=log)
                    for name in ['doubletdetection','phenograph','scipy','numpy','scikit-learn','scanpy','anndata','pandas']:
                        print(name,version(name),file=log,sep='\\t')
                    print('doubletdetection.py_SHA256',sha,file=log,sep='\\t')
            except Exception as exc:
                print('Restore the DoubletDetection 4.2 environment.', str(exc))
                sys.exit(3)

            # PhenoGraph sort_by_size starts a process pool independent of its n_jobs argument.
            mp.cpu_count = lambda: 1
            n, g, iters, seed = map(int, sys.argv[1:5])
            p, voter = map(float, sys.argv[5:7])
            triples = np.fromfile('counts.bin',dtype='>i4').reshape(-1,3)
            mat = csr_matrix((triples[:,2].astype(float),(triples[:,0],triples[:,1])),shape=(n,g))
            del triples
            model = dd.BoostClassifier(n_iters=iters,clustering_algorithm='phenograph',standard_scaling=True,random_state=seed)
            calls = model.fit(mat).predict(p_thresh=p, voter_thresh=voter)
            scores = np.ma.filled(model.doublet_score(), np.nan)
            cols = np.column_stack((model.all_log_p_values_.T,scores,model.voting_average_,calls))
            if cols.shape != (n,iters+3):
                raise RuntimeError('Unexpected score shape')
            np.savetxt('provider.tsv',cols,fmt='%.17g',delimiter='\\t')
            parts = np.concatenate((model.communities_,model.synth_communities_),axis=1).T
            if parts.shape != (n+n//4,iters) or not np.all(np.isfinite(parts) & (parts == np.floor(parts))):
                raise RuntimeError('Unexpected community assignments')
            np.savetxt('classes.tsv',parts,fmt='%d',delimiter='\\t')
            """;
}
