/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Use PhenoGraph's own graph, optimizer and size-based labels in an isolated process. */
final class PhenoGraphRuntime {
    private PhenoGraphRuntime() {}

    static final String CODE = """
            import csv, hashlib, os, sys
            import multiprocessing as mp
            from importlib.metadata import version
            from pathlib import Path
            for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
                os.environ[name] = '1'
            # sort_by_size uses mp.cpu_count() even when cluster(n_jobs=1).
            # Bound that last process pool in this child without changing cluster operations.
            mp.cpu_count = lambda: 1
            preset, seed, keep = sys.argv[1:]
            try:
                if version('PhenoGraph') != '1.5.7':
                    raise ImportError('Expected PhenoGraph 1.5.7')
                import numpy as np
                import phenograph
                from scipy import sparse
                versions = [(name, version(name)) for name in
                    ('PhenoGraph', 'igraph', 'leidenalg', 'numpy', 'scipy', 'scikit-learn')]
                versions.append(('Python', sys.version.split()[0]))
                folder = Path(phenograph.__file__).parent
                for file in ('cluster.py', 'core.py'):
                    versions.append((file + '_sha256', hashlib.sha256((folder / file).read_bytes()).hexdigest()))
                if preset == 'sweep':
                    if sys.platform not in ('linux', 'darwin', 'win32', 'cygwin'):
                        raise ImportError('Unsupported Louvain platform')
                    for tool in ('convert', 'community', 'hierarchy'):
                        prefix = 'linux-' if sys.platform == 'linux' else ''
                        suffix = '.exe' if sys.platform in ('win32', 'cygwin') else ''
                        binary = folder / 'louvain' / (prefix + tool + suffix)
                        if not binary.is_file() or not os.access(binary, os.X_OK):
                            raise ImportError('Missing or non-executable Louvain tool ' + binary.name)
                        versions.append((tool + '_sha256', hashlib.sha256(binary.read_bytes()).hexdigest()))
            except Exception as ex:
                print('Restore the environment in docs/phenograph.md.', str(ex))
                sys.exit(3)
            with open('runtime.tsv', 'w', newline='', encoding='utf-8') as f:
                writer = csv.writer(f, delimiter='\\t')
                writer.writerow(['package', 'version_or_hash'])
                writer.writerows(versions)
            data = np.loadtxt('pcs.txt', ndmin=2)
            if preset == 'sweep':
                ks = range(10, 101, 5)
                options = {'clustering_algo':'louvain'}
            else:
                k, res = {'broad':(15, 0.2), 'cd4':(60, 0.08)}[preset]
                ks = [k]
                options = {'clustering_algo':'leiden', 'resolution_parameter':res,
                           'seed':None if seed == 'auto' else int(seed)}
            with open('scores.tsv', 'w', newline='', encoding='utf-8') as f:
                writer = csv.writer(f, delimiter='\\t')
                writer.writerow(['k', 'components', 'edges', 'q'])
                for k in ks:
                    print('PhenoGraph k', k, flush=True)
                    labels, graph, q = phenograph.cluster(data, k=k, n_jobs=1, **options)
                    n = len(data)
                    if labels.shape != (n,) or labels.dtype.kind not in ('i','u') or graph.shape != (n,n):
                        raise ValueError('Unexpected label or graph dimensions')
                    if not np.isfinite(q) or not np.isfinite(graph.data).all():
                        raise ValueError('Nonfinite modularity or graph weights')
                    components = sparse.csgraph.connected_components(graph, directed=False, return_labels=False)
                    writer.writerow([k, components, graph.nnz, q])
                    np.savetxt('calls-%d.txt' % k, labels, fmt='%d')
                    if keep == 'yes':
                        sparse.save_npz('graph-%d.npz' % k, graph)
                    del graph, labels
            """;
}
