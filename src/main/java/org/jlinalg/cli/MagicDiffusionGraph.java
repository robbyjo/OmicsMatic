/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Sparse additive, locally scaled diffusion graph for MAGIC 3.0.0. */
final class MagicDiffusionGraph {
    private static final double THRESHOLD = 1e-4;
    private static final int SEARCH_MULTIPLIER = 6;
    record Row(int[] columns, double[] affinity) {}
    private final Row[] rows;
    private final double[] degrees;
    private final long entries;

    private MagicDiffusionGraph(Row[] rows) {
        this.rows = rows;
        degrees = new double[rows.length];
        long total = 0;
        for (int i = 0; i < rows.length; i++) {
            for (double w : rows[i].affinity) degrees[i] += w;
            if (!(degrees[i] > 0) || !Double.isFinite(degrees[i]))
                throw new IllegalArgumentException("No finite positive kernel degree for row " + (i+1));
            total += rows[i].columns.length;
        }
        entries = total;
    }

    long entries() { return entries; }

    static MagicDiffusionGraph build(double[][] x, int k, int kMax, double decay, boolean floatBandwidth,
                                     List<String> warnings) {
        int n = x.length;
        if (n < 3) throw new IllegalArgumentException("Graph construction needs at least three cells (graphtools requires knn ≤ n−2)");
        if (k > n-2) {
            k = n-2;
            warnings.add("Reduced knn to " + k + " (cell count minus two) as in graphtools.");
        }
        if (kMax < k) {
            kMax = k;
            warnings.add("Raised knn-max to the effective knn as in graphtools.");
        }
        int rank = k+1;
        int cap = Math.addExact(kMax, 1);
        boolean binary = Double.isNaN(decay);
        int search = binary ? rank : Math.toIntExact(Math.min((long)rank * SEARCH_MULTIPLIER, cap));
        var tree = new RannTree(x, false);
        RannTree.Neighbors[] neighbors = new RannTree.Neighbors[n];
        int[] counts = new int[n];
        double[] widths = new double[n], radii = new double[n];
        var expand = new ArrayList<Integer>();
        int duplicates = 0;
        for (int i = 0; i < n; i++) {
            neighbors[i] = query(tree, x[i], search, n);
            counts[i] = search;
            double[] d2 = neighbors[i].squaredDistances();
            if (d2[1] == 0) duplicates++;
            if (!binary) {
                double bw = Math.sqrt(d2[k]);
                widths[i] = floatBandwidth ? (double)(float)bw : Math.max(bw, Math.ulp(1.0));
                radii[i] = widths[i] * Math.pow(-Math.log(THRESHOLD), 1 / decay);
                if (Math.sqrt(d2[search-1]) < radii[i]) expand.add(i);
            }
        }
        if (duplicates > 0) warnings.add(duplicates + " cells have coincident graph coordinates; repeated measurements were retained.");
        if (!binary && search < cap) {
            // The release may switch to an uncapped radius query for a small group of long-tailed rows.
            search = grow(search, cap);
            while (expand.size() > n/10 && search < n/2.0 && search < cap) {
                var next = new ArrayList<Integer>();
                for (int i : expand) {
                    neighbors[i] = query(tree, x[i], search, n);
                    counts[i] = search;
                    if (Math.sqrt(neighbors[i].squaredDistances()[search-1]) < radii[i]) next.add(i);
                }
                expand = next;
                search = grow(search, cap);
            }
            for (int i : expand) {
                if (search == cap) {
                    neighbors[i] = query(tree, x[i], cap, n);
                    counts[i] = cap;
                } else {
                    int limit = counts[i];
                    do {
                        limit = Math.toIntExact(Math.min(n, 2L * limit));
                        neighbors[i] = query(tree, x[i], limit, n);
                    } while (limit < n && Math.sqrt(neighbors[i].squaredDistances()[limit-1]) <= radii[i]);
                    counts[i] = limit;
                }
            }
        }
        Row[] directed = new Row[n];
        int boundaryTies = 0;
        for (int i = 0; i < n; i++) {
            int count = counts[i];
            double[] d2 = neighbors[i].squaredDistances();
            int[] ids = neighbors[i].indices();
            if (count < n && d2[count] == d2[count-1] && weight(d2[count], widths[i], decay) >= THRESHOLD)
                boundaryTies++;
            long[] keys = new long[count];
            int kept = 0;
            for (int j = 0; j < count; j++)
                if (weight(d2[j], widths[i], decay) >= THRESHOLD)
                    keys[kept++] = ((long)(ids[j]-1) << 32) | j;
            Arrays.sort(keys, 0, kept);
            int[] columns = new int[kept];
            double[] affinity = new double[kept];
            for (int j = 0; j < kept; j++) {
                columns[j] = (int)(keys[j] >>> 32);
                affinity[j] = weight(d2[(int)keys[j]], widths[i], decay);
            }
            directed[i] = new Row(columns, affinity);
        }
        if (boundaryTies > 0) warnings.add(boundaryTies + " rows have equally distant cells across an active neighbor cutoff. "
                + "The exact Euclidean search can select different tied cells from scikit-learn. Supply its exported --graph for those identities.");
        return symmetrize(directed);
    }

    private static int grow(int current, int cap) {
        return Math.toIntExact(Math.min((long)current * SEARCH_MULTIPLIER, cap));
    }

    private static RannTree.Neighbors query(RannTree tree, double[] x, int count, int n) {
        if (count > n) throw new IllegalArgumentException("graphtools would request " + count + " neighbors from " + n
                + " cells. Lower --knn-max to at most " + (n-1) + ".");
        int lookahead = count == n ? n : count+1;
        return tree.nearest(x, lookahead, RannTree.Search.STANDARD, 0, 0);
    }

    private static double weight(double d2, double bandwidth, double decay) {
        if (Double.isNaN(decay) || d2 == 0) return 1;
        return Math.exp(-Math.pow(Math.sqrt(d2) / bandwidth, decay));
    }

    private static MagicDiffusionGraph symmetrize(Row[] directed) {
        int n = directed.length;
        int[] counts = new int[n];
        for (Row row : directed)
            for (int j : row.columns) counts[j]++;
        var transpose = new Row[n];
        for (int j = 0; j < n; j++) transpose[j] = new Row(new int[counts[j]], new double[counts[j]]);
        Arrays.fill(counts, 0);
        for (int i = 0; i < n; i++) {
            Row row = directed[i];
            for (int m = 0; m < row.columns.length; m++) {
                int j = row.columns[m], pos = counts[j]++;
                transpose[j].columns[pos] = i;
                transpose[j].affinity[pos] = row.affinity[m];
            }
        }
        Row[] result = new Row[n];
        for (int i = 0; i < n; i++) {
            Row a = directed[i], b = transpose[i];
            int[] cols = new int[a.columns.length+b.columns.length];
            double[] values = new double[cols.length];
            int l = 0, r = 0, count = 0;
            while (l < a.columns.length || r < b.columns.length) {
                int c1 = l == a.columns.length ? Integer.MAX_VALUE : a.columns[l];
                int c2 = r == b.columns.length ? Integer.MAX_VALUE : b.columns[r];
                int j = Math.min(c1, c2);
                double sum = 0;
                if (c1 == j) sum = a.affinity[l++];
                if (c2 == j) sum += b.affinity[r++];
                cols[count] = j;
                values[count++] = sum/2;
            }
            result[i] = new Row(Arrays.copyOf(cols, count), Arrays.copyOf(values, count));
        }
        return new MagicDiffusionGraph(result);
    }

    static MagicDiffusionGraph read(Path file, List<String> cells) throws IOException {
        var indices = new HashMap<String,Integer>();
        var entries = new ArrayList<SortedMap<Integer,double[]>>();
        for (int i = 0; i < cells.size(); i++) {
            indices.put(cells.get(i), i);
            entries.add(new TreeMap<>());
        }
        ScDistNativeCli.read(file, List.of("cell","neighbor","affinity","transition"), v -> {
            Integer i = indices.get(v[0]), j = indices.get(v[1]);
            if (i == null || j == null) throw new IllegalArgumentException("Unknown graph cell ID");
            double affinity = Double.parseDouble(v[2]), transition = Double.parseDouble(v[3]);
            if (!(affinity > 0 && affinity <= 1 && transition > 0 && transition <= 1))
                throw new IllegalArgumentException("Expected positive finite affinity and transition at most one");
            if (entries.get(i).putIfAbsent(j,new double[]{affinity,transition}) != null)
                throw new IllegalArgumentException("Repeated graph edge " + v[0] + " / " + v[1]);
        });
        var rows = new Row[cells.size()];
        for (int i = 0; i < rows.length; i++) {
            var row = entries.get(i);
            int[] columns = new int[row.size()];
            double[] values = new double[row.size()];
            int pos = 0;
            for (var e : row.entrySet()) {
                int j = e.getKey();
                double affinity = e.getValue()[0];
                double[] reverse = entries.get(j).get(i);
                if (reverse == null || Math.abs(reverse[0] - affinity) > 1e-12)
                    throw new IOException("Non-symmetric MAGIC affinity for " + cells.get(i) + " / " + cells.get(j));
                columns[pos] = j;
                values[pos++] = affinity;
            }
            rows[i] = new Row(columns, values);
        }
        var graph = new MagicDiffusionGraph(rows);
        for (int i = 0; i < rows.length; i++)
            for (var edge : entries.get(i).values())
                if (Math.abs(edge[0]/graph.degrees[i] - edge[1]) > 1e-10)
                    throw new IOException("Inconsistent normalized transition in graph for " + cells.get(i));
        return graph;
    }

    double[][] diffuse(double[][] input, int steps) {
        double[][] current = input;
        double[][] next = new double[input.length][input[0].length];
        for (int step = 0; step < steps; step++) {
            for (int i = 0; i < rows.length; i++) {
                double[] target = next[i];
                Arrays.fill(target, 0);
                Row row = rows[i];
                for (int e = 0; e < row.columns.length; e++) {
                    double weight = row.affinity[e]/degrees[i];
                    double[] source = current[row.columns[e]];
                    for (int j = 0; j < target.length; j++) target[j] += weight*source[j];
                }
            }
            double[][] previous = current;
            current = next;
            if (step+1 < steps) next = previous == input ? new double[input.length][input[0].length] : previous;
        }
        return current;
    }

    void write(VariantScoreAnalysis.TableWriter writer, List<String> cells) throws IOException {
        for (int i = 0; i < rows.length; i++) {
            Row row = rows[i];
            for (int j = 0; j < row.columns.length; j++)
                writer.printRecord(cells.get(i), cells.get(row.columns[j]), row.affinity[j], row.affinity[j]/degrees[i]);
        }
    }
}
