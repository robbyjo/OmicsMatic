/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Prepared human atlas embeddings. Coordinates are already in a common basis. */
final class AtlasNeighborsCli {
    private AtlasNeighborsCli() {}

    private static final String HELP = """
            atlas-neighbors query --reference REF.tsv --query QUERY.tsv --python EXE --out NEW [--k 100]
            atlas-neighbors integrate --input PCS.tsv --python EXE --out NEW [--k 20]
            UTF-8 TSV rows have cell, then batch for integrate, then numeric coordinates.
            Query requires identical feature columns. Integration requires contiguous batches.
            Options: --seed 0 --timeout 1800 (seconds). See docs/literature/atlas-neighbors.md
            for the tested Python requirements. Missing runtime skips (3), invalid data fails (2).
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            String op = args[0];
            boolean query = switch (op) {
                case "query" -> true;
                case "integrate" -> false;
                default -> throw new IllegalArgumentException("Use atlas-neighbors query or integrate.");
            };
            var keys = new HashSet<>(Set.of("out", "python", "k", "timeout", "seed"));
            keys.addAll(query ? Set.of("reference", "query") : Set.of("input"));
            var o = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), keys);
            return VariantScoreAnalysis.execute("atlas-neighbors", op, o, out, err, (dir, m, warnings) -> {
                int k = FollowupSupport.integer(o, "k", query ? 100 : 20, 1, Integer.MAX_VALUE);
                int seed = FollowupSupport.integer(o, "seed", 0, 0, Integer.MAX_VALUE);
                int timeout = FollowupSupport.integer(o, "timeout", 1800, 1, 86400);
                Matrix x = read(input(o, query ? "reference" : "input"), !query, dir.resolve("x.bin"));
                Matrix y = null;
                if (query) {
                    y = read(input(o, "query"), false, dir.resolve("y.bin"));
                    if (!x.header.equals(y.header)) throw new IOException("Use identical ordered axes for reference and query.");
                    if (x.cells.size() < 31 || k > x.cells.size())
                        throw new IOException("Supply at least 31 reference cells and k <= reference size.");
                    m.put("reference_sha256", x.pin.sha256());
                    m.put("query_sha256", y.pin.sha256());
                    m.put("query_cells", y.cells.size());
                } else {
                    if (x.sizes.size() < 2 || Collections.min(x.sizes.values()) < k)
                        throw new IOException("Supply at least two contiguous batches with at least k cells each.");
                    m.put("input_sha256", x.pin.sha256());
                    m.put("batches", x.sizes.size());
                    Files.write(dir.resolve("sizes.txt"), x.sizes.values().stream().map(Object::toString).toList());
                }
                m.put("cells", x.cells.size());
                m.put("axes", x.dim);
                m.put("k", k);
                m.put("seed", seed);
                if (query) {
                    m.put("metric", "euclidean");
                    m.put("weight", "squared Jaccard");
                }
                Path script = dir.resolve("provider.py"), log = dir.resolve("provider.log");
                Files.writeString(script, PROVIDER);
                String exe = FollowupSupport.executable(o.getOrDefault("python", "python"));
                int rc = process(List.of(exe, "-I", "-B", script.toString(), op, "" + x.dim, "" + k, "" + seed),
                        log, dir, timeout);
                if (rc == 3) throw new VariantScoreAnalysis.Unavailable("Install atlas-neighbors/requirements.txt in the selected --python environment. " + diagnostic(log));
                if (rc != 0) throw new IOException("Provider failed. Check --python and the prepared embeddings. " + diagnostic(log));
                if (!Files.isRegularFile(dir.resolve("versions.txt")) || !Files.isRegularFile(dir.resolve("results.bin")))
                    throw new IOException("Missing atlas provider output. Check the selected --python runtime.");
                m.put("provider", Files.readString(dir.resolve("versions.txt")).trim());
                Path binary = dir.resolve("results.bin");
                try (var in = new DataInputStream(new BufferedInputStream(Files.newInputStream(binary)))) {
                    if (query) graph(dir, x, y, in, k);
                    else if (!integrated(dir, x, in)) warnings.add("WARNING. No coordinates changed. Review batch overlap and k before using this result.");
                    if (in.read() != -1) throw new IOException("Unexpected extra provider records.");
                } catch (EOFException e) {
                    throw new IOException("Incomplete atlas provider results.", e);
                }
                x.pin.check();
                if (y != null) y.pin.check();
                Files.delete(binary);
                Files.delete(dir.resolve("x.bin"));
                if (query) Files.delete(dir.resolve("y.bin"));
                else Files.delete(dir.resolve("sizes.txt"));
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage());
            return 2;
        }
    }

    private record Matrix(Pin pin, List<String> header, List<String> cells,
                          Map<String,Integer> sizes, int dim) {}

    private static Matrix read(Pin pin, boolean batches, Path dest) throws IOException {
        try (var rows = open(pin.path(), "cell");
             var data = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(dest)))) {
            var h = rows.getHeaderNames();
            int offset = batches ? 2 : 1;
            if (h.size() <= offset || !h.get(0).equals("cell") || batches && !h.get(1).equals("batch"))
                throw new IOException("Expected cell" + (batches ? ", batch" : "") + " and numeric axes in order.");
            Set<String> cells = new LinkedHashSet<>();
            Map<String,Integer> sizes = new LinkedHashMap<>();
            String last = null;
            for (var row : rows) {
                String id = field(row, "cell");
                if (!cells.add(id)) throw new IOException("Duplicate cell at row " + row.getRecordNumber());
                if (batches) {
                    String batch = field(row, "batch");
                    if (!batch.equals(last) && sizes.containsKey(batch))
                        throw new IOException("Group cells into contiguous batches.");
                    sizes.merge(batch, 1, Integer::sum);
                    last = batch;
                }
                for (int j = offset; j < h.size(); j++) {
                    String name = h.get(j);
                    double v = number(field(row, name), name);
                    if (!Float.isFinite((float) v)) throw new IOException("Coordinate exceeds float range in " + name);
                    data.writeDouble(v);
                }
            }
            if (cells.isEmpty()) throw new IOException("Supply at least one cell.");
            return new Matrix(pin, h, List.copyOf(cells), sizes, h.size() - offset);
        }
    }

    static double weight(int shared, int k) {
        double j = shared / (2.0 * k - shared);
        return j * j;
    }

    private static void graph(Path dir, Matrix ref, Matrix query, DataInputStream in, int k) throws IOException {
        int[][] neighbors = new int[ref.cells.size()][k];
        BitSet seen = new BitSet(ref.cells.size());
        float[] distances = new float[k];
        try (var rr = output(dir, "reference.tsv", "cell", "rank", "neighbor", "distance");
             var qr = output(dir, "neighbors.tsv", "cell", "rank", "neighbor", "distance", "shared", "weight")) {
            for (int i = 0; i < neighbors.length; i++) {
                int[] ids = neighbors[i];
                readNeighbors(in, ids, distances, seen, neighbors.length);
                for (int j = 0; j < k; j++)
                    rr.printRecord(ref.cells.get(i), j + 1, ref.cells.get(ids[j]), distances[j]);
                Arrays.sort(ids);
            }
            int[] ids = new int[k];
            for (String id : query.cells) {
                readNeighbors(in, ids, distances, seen, neighbors.length);
                for (int j = 0; j < k; j++) {
                    int shared = 0;
                    for (int other : neighbors[ids[j]]) if (seen.get(other)) shared++;
                    qr.printRecord(id, j + 1, ref.cells.get(ids[j]), distances[j], shared, weight(shared, k));
                }
            }
        }
    }

    private static void readNeighbors(DataInputStream in, int[] ids, float[] distances,
                                      BitSet seen, int n) throws IOException {
        seen.clear();
        for (int j = 0; j < ids.length; j++) {
            int i = in.readInt();
            if (i < 0 || i >= n || seen.get(i)) throw new IOException("Invalid neighbor set. Check k and embedding quality.");
            ids[j] = i;
            seen.set(i);
        }
        for (int j = 0; j < ids.length; j++) {
            float d = in.readFloat();
            if (!Float.isFinite(d) || d < 0 || j > 0 && d < distances[j-1])
                throw new IOException("Invalid neighbor distance. Check coordinates and k.");
            distances[j] = d;
        }
    }

    private static boolean integrated(Path dir, Matrix x, DataInputStream in) throws IOException {
        boolean changed = false;
        try (var table = output(dir, "integrated.tsv", x.header.toArray(String[]::new));
             var source = new DataInputStream(new BufferedInputStream(Files.newInputStream(dir.resolve("x.bin"))))) {
            int i = 0;
            Object[] row = new Object[x.dim + 2];
            for (var batch : x.sizes.entrySet()) {
                row[1] = batch.getKey();
                for (int j = 0; j < batch.getValue(); j++) {
                    row[0] = x.cells.get(i++);
                    for (int col = 2; col < row.length; col++) {
                        double v = in.readDouble();
                        if (!Double.isFinite(v)) throw new IOException("Scanorama returned nonfinite PCs.");
                        changed |= v != source.readDouble();
                        row[col] = v;
                    }
                    table.printRecord(row);
                }
            }
        }
        return changed;
    }

    private static final String PROVIDER = """
            import os, sys, random
            from importlib.metadata import version, PackageNotFoundError
            from pathlib import Path
            for flag in ['NUMBA_NUM_THREADS','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS']:
                os.environ[flag] = '1'
            op = sys.argv[1]
            dim, k, seed = map(int, sys.argv[2:])
            pins = {'pynndescent':'0.5.13'} if op == 'query' else {'scanorama':'1.7.4','scanpy':'1.10.4'}
            try:
                for name, expected in pins.items():
                    if version(name) != expected:
                        print('Required', name, expected, 'found', version(name))
                        sys.exit(3)
                import numpy as np
                if op == 'query':
                    from pynndescent import NNDescent
                else:
                    import scanpy.external as sce
                    from anndata import AnnData
            except (ImportError, OSError, PackageNotFoundError) as exc:
                print('Missing runtime dependency:', exc)
                sys.exit(3)
            versions = [name+'='+version(name) for name in [*pins,'numpy','scipy','scikit-learn','numba']]
            Path('versions.txt').write_text('Python '+sys.version.split()[0]+' '+ ' '.join(versions))
            random.seed(seed)
            np.random.seed(seed)
            def load(name):
                return np.fromfile(name+'.bin',dtype='>f8').reshape(-1,dim).astype(float)
            x = load('x')
            with open('results.bin','wb') as writer:
                if op == 'query':
                    index = NNDescent(x, random_state=seed, n_jobs=1)
                    for matrix in (x, load('y')):
                        ids, distances = index.query(matrix, k=k)
                        if ids.shape != (len(matrix), k) or distances.shape != ids.shape:
                            raise ValueError('Unexpected query result shape')
                        packed = np.empty((len(matrix), 2*k), dtype='>i4')
                        packed[:,:k] = ids
                        packed.view('>f4')[:,k:] = distances
                        packed.tofile(writer)
                else:
                    sizes = list(map(int,Path('sizes.txt').read_text().split()))
                    data = AnnData(np.zeros((len(x),1)))
                    data.obs['batch'] = np.repeat([str(i) for i in range(len(sizes))],sizes)
                    data.obsm['X_pca'] = x
                    # Match the Scanpy 1.9.2 call to assemble with its default batch_size.
                    sce.pp.scanorama_integrate(data,'batch',knn=k,batch_size=None)
                    result = data.obsm['X_scanorama']
                    if result.shape != x.shape:
                        raise ValueError('Unexpected integration result shape')
                    result.astype('>f8').tofile(writer)
            """;
}
