/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import org.jlinalg.mrpresso.MrPressoRandom;

/** RANN, half-Jaccard multigraph and resolution-one weighted Louvain for quantitative cell measurements. */
public final class RphenographClustering {
    private RphenographClustering() {}

    public record Result(int[] neighbors, RphenographJaccard099.Coefficients coefficients,
            int[] graphIndex, int[] membership, int vertices, int clusters, double modularity, int levels, int neighborThreads) {}

    public static Result cluster(double[][] values, int k, int seed) {
        return cluster(values, k, seed, 1);
    }

    public static Result cluster(double[][] values, int k, int seed, int threads) {
        return cluster(values, k, seed, threads, "2.3.1");
    }

    public static Result cluster(double[][] values, int k, int seed, int threads, String igraphVersion) {
        boolean swapEachPass = switch (igraphVersion) {
            case "2.3.1" -> true;
            case "2.0.3" -> false;
            default -> throw new IllegalArgumentException("Choose native --igraph-version 2.3.1 or 2.0.3");
        };
        if (threads < 1 || threads > 256) throw new IllegalArgumentException("Choose 1 through 256 neighbor threads");
        if (values.length < 4 || values[0].length < 1 || k < 2 || k > values.length - 2) {
            throw new IllegalArgumentException("Use 2 <= k <= cell count - 2 and at least one feature. The original R matrix drops a dimension at k=1");
        }
        int workers = Math.min(Math.min(values.length, threads), Runtime.getRuntime().availableProcessors());
        int[] neighbors = new RannNeighbors(values).neighbors(k, workers);
        var links = RphenographJaccard099.compute(values.length, k, neighbors, Long.MAX_VALUE);
        int edges = links.positiveRows();
        if (edges < 2) throw new IllegalArgumentException("Too few positive Jaccard links for the original weighted graph. Inspect k and the feature matrix");
        // graph_from_data_frame creates vertices from unique(c(from, to)) in that order.
        int[] vertex = new int[values.length];
        Arrays.fill(vertex, -1);
        int vertices = 0;
        for (int edge = 0; edge < edges; edge++) {
            int row = links.fromOneBased(edge) - 1;
            if (vertex[row] < 0) vertex[row] = vertices++;
        }
        for (int edge = 0; edge < edges; edge++) {
            int row = links.toOneBased(edge) - 1;
            if (vertex[row] < 0) vertex[row] = vertices++;
        }
        int[] from = new int[edges], to = new int[edges];
        double[] weight = new double[edges];
        for (int e = 0; e < edges; e++) {
            from[e] = vertex[links.fromOneBased(e) - 1];
            to[e] = vertex[links.toOneBased(e) - 1];
            weight[e] = links.weight(e);
        }
        Graph graph = new Graph(vertices, from, to, weight);
        Graph original = graph;
        int[] membership = sequence(vertices);
        var rng = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        double lastQ = Double.NEGATIVE_INFINITY;
        int levels = 0;
        for (;;) {
            int[] groups = graph.move(rng, swapEachPass);
            int count = reindex(groups);
            double q = graph.modularity(groups);
            if (count == graph.size || q < lastQ) break;
            for (int i = 0; i < membership.length; i++) membership[i] = groups[membership[i]];
            levels++;
            lastQ = q;
            graph = graph.contract(groups, count);
        }
        int[] rows = new int[values.length];
        for (int i = 0; i < rows.length; i++) if (vertex[i] >= 0) rows[i] = membership[vertex[i]] + 1;
        return new Result(neighbors, links, vertex, rows, vertices, graph.size, original.modularity(membership), levels, workers);
    }

    private static int[] sequence(int n) {
        int[] values = new int[n];
        for (int i = 0; i < n; i++) values[i] = i;
        return values;
    }

    private static int reindex(int[] labels) {
        int[] groups = new int[labels.length];
        int n = 0;
        for (int i = 0; i < labels.length; i++) {
            if (groups[labels[i]] == 0) groups[labels[i]] = ++n;
            labels[i] = groups[labels[i]] - 1;
        }
        return n;
    }

    // R igraph 2.0.3 supplies 30 random bits per R uniform. The C engine needs 32 for bounded draws.
    private static int bounded(MrPressoRandom rng, int limit) {
        long threshold = 0x100000000L % limit;
        for (;;) {
            long first = (long) (rng.uniform() * 0x40000000L);
            long next = (long) (rng.uniform() * 0x40000000L);
            long product = ((first << 2) | (next >>> 28)) * limit;
            if ((product & 0xffffffffL) >= threshold) return (int) (product >>> 32);
        }
    }

    private record Graph(int size, int[] from, int[] to, double[] weight) {
        int[] move(MrPressoRandom rng, boolean swapEachPass) {
            int[] order = sequence(size);
            for (int end = size - 1; end > 0; end--) {
                int index = bounded(rng, end + 1);
                int old = order[end];
                order[end] = order[index];
                order[index] = old;
            }
            // Incidences sort by opposite vertex, then edge order. A loop appears twice.
            int[] offsets = new int[size + 1];
            double[] total = new double[size], internal = new double[size];
            double mass = 0;
            for (int e = 0; e < weight.length; e++) {
                offsets[from[e] + 1]++;
                offsets[to[e] + 1]++;
                total[from[e]] += weight[e];
                total[to[e]] += weight[e];
                if (from[e] == to[e]) internal[from[e]] += 2 * weight[e];
                mass += weight[e];
            }
            mass *= 2;
            for (int v = 0; v < size; v++) offsets[v + 1] = Math.addExact(offsets[v + 1], offsets[v]);
            long[] incident = new long[offsets[size]];
            int[] cursors = offsets.clone();
            for (int e = 0; e < weight.length; e++) {
                incident[cursors[from[e]]++] = pair(to[e], e);
                incident[cursors[to[e]]++] = pair(from[e], e);
            }
            for (int v = 0; v < size; v++) Arrays.sort(incident, offsets[v], offsets[v + 1]);
            int[] labels = sequence(size), groupSizes = new int[size], stamps = new int[size];
            Arrays.fill(groupSizes, 1);
            int[] candidates = new int[size];
            double[] sums = new double[size];
            int stamp = 0;
            double quality = modularity(total, internal, groupSizes, mass);
            while (true) {
                int[] previous = labels.clone();
                boolean changed = false;
                // R igraph 2.3.1 exchanges two positions at the start of each pass, including its first.
                if (swapEachPass && size > 1) {
                    int a = bounded(rng, size), b = bounded(rng, size);
                    int old = order[a];
                    order[a] = order[b];
                    order[b] = old;
                }
                for (int v : order) {
                    int old = labels[v], best = old, count = 0;
                    double degree = 0, loops = 0, oldInside = 0;
                    if (++stamp == 0) {
                        Arrays.fill(stamps, 0);
                        stamp = 1;
                    }
                    for (int i = offsets[v]; i < offsets[v + 1]; i++) {
                        long link = incident[i];
                        int peer = (int) (link >>> 32), c = labels[peer];
                        double w = weight[(int) link];
                        degree += w;
                        if (stamps[c] != stamp) {
                            stamps[c] = stamp;
                            candidates[count++] = c;
                            sums[c] = 0;
                        }
                        if (v == peer) loops += w;
                        else {
                            sums[c] += w;
                            if (c == old) oldInside += w;
                        }
                    }
                    groupSizes[old]--;
                    total[old] -= degree;
                    internal[old] -= 2 * oldInside + loops;
                    double gain = 0, bestInside = oldInside;
                    // igraph enumerates candidate communities in increasing numeric order.
                    Arrays.sort(candidates, 0, count);
                    for (int j = 0; j < count; j++) {
                        int c = candidates[j];
                        double increase = sums[c] - total[c] * degree / mass;
                        if (increase > gain) {
                            best = c;
                            gain = increase;
                            bestInside = sums[c];
                        }
                    }
                    labels[v] = best;
                    groupSizes[best]++;
                    total[best] += degree;
                    internal[best] += 2 * bestInside + loops;
                    if (old != best) changed = true;
                }
                double improved = modularity(total, internal, groupSizes, mass);
                if (!changed || improved <= quality) return previous;
                quality = improved;
            }
        }

        double modularity(int[] group) {
            double[] strength = new double[size], internal = new double[size];
            int[] counts = new int[size];
            for (int c : group) counts[c]++;
            double mass = 0;
            for (int e = 0; e < from.length; e++) {
                int a = group[from[e]], b = group[to[e]];
                strength[a] += weight[e];
                strength[b] += weight[e];
                if (a == b) internal[a] += 2 * weight[e];
                mass += weight[e];
            }
            return modularity(strength, internal, counts, 2 * mass);
        }

        private static double modularity(double[] strength, double[] inside, int[] counts, double mass) {
            double sum = 0;
            for (int c = 0; c < counts.length; c++) {
                if (counts[c] > 0) sum += (inside[c] - strength[c] * strength[c] / mass) / mass;
            }
            return sum;
        }

        private static long pair(int a, int b) {
            return ((long) a << 32) | (b & 0xffffffffL);
        }

        private long contractedKey(int e, int[] groups) {
            int a = groups[from[e]], b = groups[to[e]];
            return pair(Math.max(a, b), Math.min(a, b));
        }

        Graph contract(int[] groups, int n) {
            long[] keys = new long[weight.length];
            for (int i = 0; i < weight.length; i++) keys[i] = contractedKey(i, groups);
            Arrays.sort(keys);
            int count = 0;
            for (long key : keys) if (count == 0 || key != keys[count - 1]) keys[count++] = key;
            int[] a = new int[count], b = new int[count];
            double[] w = new double[count];
            for (int e = 0; e < count; e++) {
                a[e] = (int) (keys[e] >>> 32);
                b[e] = (int) keys[e];
            }
            for (int e = 0; e < weight.length; e++) {
                w[Arrays.binarySearch(keys, 0, count, contractedKey(e, groups))] += weight[e];
            }
            return new Graph(n, a, b, w);
        }
    }
}
