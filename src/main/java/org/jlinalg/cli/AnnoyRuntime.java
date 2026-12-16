/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** R021 ISS-Patcher get_knn_indices. Only binary coordinates cross the process boundary. */
final class AnnoyRuntime {
    private AnnoyRuntime() {}

    static final String CODE = """
            import hashlib, struct, sys
            from importlib.metadata import version
            from pathlib import Path
            try:
                if version('annoy') != '1.17.3':
                    raise ImportError('Expected annoy==1.17.3')
                import annoy
                extension = Path(annoy.annoylib.__file__)
                digest = hashlib.sha256(extension.read_bytes()).hexdigest()
            except Exception as ex:
                print('Restore the Annoy 1.17.3 Python environment.', str(ex))
                sys.exit(3)

            dimensions, reference, queries, k, jobs = map(int, sys.argv[1:])
            vector = struct.Struct('>' + str(dimensions) + 'f')
            def rows(name, n):
                with open(name, 'rb') as f:
                    for i in range(n):
                        yield i, vector.unpack(f.read(vector.size))
                    if f.read(1):
                        raise ValueError('Extra coordinates in ' + name)

            index = annoy.AnnoyIndex(dimensions, metric='euclidean')
            for i, row in rows('reference.bin', reference):
                index.add_item(i, row)
            if jobs == -1:
                index.build(10)
            else:
                index.build(10, n_jobs=jobs)
            if index.get_n_items() != reference or index.get_n_trees() != 10:
                raise ValueError('Incorrect Annoy index size')
            with open('hits.tsv', 'x', encoding='ascii') as f:
                for i, row in rows('query.bin', queries):
                    labels, distances = index.get_nns_by_vector(row, k, include_distances=True)
                    if len(labels) != k or len(distances) != k:
                        raise ValueError('Incomplete Annoy result at query ' + str(i+1))
                    for j, d in zip(labels, distances):
                        print(i, j, d, sep='\\t', file=f)
            with open('runtime.tsv', 'x', encoding='ascii') as f:
                print('python', 'annoy', 'extension_sha256', sep='\\t', file=f)
                print(sys.version.split()[0], version('annoy'), digest, sep='\\t', file=f)
            """;
}
