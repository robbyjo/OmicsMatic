/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import org.jlinalg.embedding.UmapFuzzy;

/** Exact search on an explicit cell representation. Memory scales with the retained edges. */
final class ScanpyNeighbors {
    private ScanpyNeighbors() {}

    record Nearest(int[][] indices, double[][] distances, int cutoffTies, int zeroDistances) {}

    static Nearest search(double[][] x, int k, String metric, List<String> warnings) {
        int n = x.length, width = k - 1;
        if (k < 2 || k >= n)
            throw new IllegalArgumentException("Set --n-neighbors to at least 2 and below the number of cells");
        return searchNonSelf(x,width,metric,warnings);
    }

    // cell-embed counts nonself neighbors and permits all n-1 other rows.
    static Nearest searchNonSelf(double[][] x, int width, String metric, List<String> warnings) {
        int n = x.length;
        if (width < 1 || width >= n)
            throw new IllegalArgumentException("Require 1 to n-1 nonself neighbors");
        long size = (long)n * width;
        if (size > (Integer.MAX_VALUE - 8) / 2 || size * 72 > Runtime.getRuntime().maxMemory() / 2)
            throw new IllegalArgumentException("Graph too large for this heap. Reduce --n-neighbors or use a smaller input");
        if (metric.equals("cosine")) {
            int zeros = 0;
            for (double[] row : x) {
                double norm = 0;
                for (double v : row) norm = Math.hypot(norm,v);
                if (!Double.isFinite(norm)) throw new IllegalArgumentException("Rescale large cosine coordinates");
                if (norm == 0) zeros++;
                // sklearn leaves near-zero scales unchanged for double input.
                if (norm >= 10 * Math.ulp(1.0))
                    for (int j = 0; j < row.length; j++) row[j] /= norm;
            }
            if (zeros > 0) warnings.add("WARNING. " + zeros + " cells have zero norm. "
                    + "Cosine distances from these cells are one. Check the selected dimensions.");
        }
        Heap[] rows = new Heap[n];
        for (int i = 0; i < n; i++) rows[i] = new Heap(width);
        for (int i = 0; i < n; i++) {
            for (int j = i + 1; j < n; j++) {
                double d = distance(x[i], x[j], metric);
                if (!Double.isFinite(d)) throw new IllegalArgumentException("Distance overflow. Rescale the matrix");
                rows[i].offer(j,d);
                rows[j].offer(i,d);
            }
        }
        int[][] indices = new int[n][];
        double[][] distances = new double[n][];
        int ties = 0, zeros = 0;
        for (int i = 0; i < n; i++) {
            Heap h = rows[i];
            if (h.excluded == h.values[0]) ties++;
            h.sort();
            indices[i] = h.indices;
            distances[i] = h.values;
            for (double d : h.values) if (d == 0) zeros++;
        }
        if (ties > 0) warnings.add("WARNING. " + ties + " cells have ties at the neighbor cutoff. "
                + "This run favors earlier input rows. Check tied cells before comparing graph edges with Scanpy.");
        if (zeros > 0) warnings.add("WARNING. Retained " + zeros + " zero-distance nonself entries. "
                + "Check for duplicate or collinear rows. Scanpy versions differ in their handling of zeros and self.");
        return new Nearest(indices,distances,ties,zeros);
    }

    private static double distance(double[] x, double[] y, String metric) {
        double sum = 0;
        switch (metric) {
            case "euclidean" -> {
                for (int j = 0; j < x.length; j++) {
                    double d = x[j] - y[j];
                    sum += d*d;
                }
                if (sum > 0 && Double.isFinite(sum)) return Math.sqrt(sum);
                double norm = 0;
                for (int j = 0; j < x.length; j++) norm = Math.hypot(norm, x[j] - y[j]);
                return norm;
            }
            case "cosine" -> {
                for (int j = 0; j < x.length; j++) sum += x[j]*y[j];
                return Math.min(2, Math.max(0, 1-sum));
            }
            case "manhattan" -> {
                for (int j = 0; j < x.length; j++) sum += Math.abs(x[j] - y[j]);
                return sum;
            }
            default -> throw new IllegalArgumentException("Choose euclidean, cosine or manhattan");
        }
    }

    /** A max heap per cell. Keep the closest rejected distance for cutoff tie diagnostics. */
    private static final class Heap {
        final int[] indices;
        final double[] values;
        double excluded = Double.POSITIVE_INFINITY;
        int count;

        Heap(int capacity) {
            indices = new int[capacity];
            values = new double[capacity];
        }

        void offer(int id, double d) {
            if (count < values.length) {
                indices[count] = id;
                values[count++] = d;
                if (count == values.length)
                    for (int i = count/2-1; i >= 0; i--) sift(i);
            } else if (values[0] > d || values[0] == d && indices[0] > id) {
                excluded = Math.min(excluded,values[0]);
                indices[0] = id;
                values[0] = d;
                sift(0);
            } else excluded = Math.min(excluded,d);
        }

        private boolean larger(int a, int b) {
            return values[a] > values[b] || values[a] == values[b] && indices[a] > indices[b];
        }

        private void swap(int a, int b) {
            int id = indices[a];
            indices[a] = indices[b];
            indices[b] = id;
            double d = values[a];
            values[a] = values[b];
            values[b] = d;
        }

        private void sift(int i) {
            while (i < count/2) {
                int child = 2*i + 1;
                if (child+1 < count && larger(child+1,child)) child++;
                if (!larger(child,i)) return;
                swap(i,child);
                i = child;
            }
        }

        void sort() {
            while (count > 1) {
                swap(0,--count);
                sift(0);
            }
        }
    }

    @FunctionalInterface
    interface EdgeWriter {
        void edge(int i, int j, double weight) throws IOException;
    }

    static void connect(Nearest nn, String method, String solver, EdgeWriter writer) throws IOException {
        int n = nn.indices.length;
        if (method.equals("umap")) {
            var graph = UmapFuzzy.scanpy(nn.indices,nn.distances,solver.equals("newton"));
            for (int i = 0; i < n; i++)
                for (int p = graph.offsets()[i]; p < graph.offsets()[i+1]; p++)
                    writer.edge(i,graph.columns()[p],graph.weights()[p]);
            return;
        }
        boolean gaussian = method.equals("gauss");
        int[][] ids = new int[n][];
        double[] variance = new double[n];
        for (int i = 0; i < n; i++) {
            ids[i] = nn.indices[i].clone();
            Arrays.sort(ids[i]);
            if (gaussian) {
                double[] d = nn.distances[i];
                double a = d[(d.length-1)/2], b = d[d.length/2];
                variance[i] = (a*a + b*b)/2;
                if (!(variance[i] > 0) || !Double.isFinite(variance[i]))
                    throw new IOException("Invalid Gaussian bandwidth. Check duplicates, scale and --n-neighbors");
            }
        }
        // Process the sparse union once per pair, preserving one-sided edges.
        for (int i = 0; i < n; i++) {
            for (int p = 0; p < nn.indices[i].length; p++) {
                int j = nn.indices[i][p];
                boolean reciprocal = Arrays.binarySearch(ids[j],i) >= 0;
                if (j < i && reciprocal) continue;
                double w;
                if (gaussian) {
                    double d = nn.distances[i][p], den = variance[i]+variance[j];
                    w = Math.sqrt(2*Math.sqrt(variance[i])*Math.sqrt(variance[j])/den) * Math.exp(-d*d/den);
                    if (!Double.isFinite(w)) throw new IOException("Gaussian weight overflow. Rescale the matrix");
                } else {
                    int overlap = shared(ids[i], ids[j]);
                    w = (reciprocal ? 1.0 : 0.5)*overlap/(2*ids[i].length - overlap);
                }
                if (w > 0) {
                    writer.edge(i,j,w);
                    writer.edge(j,i,w);
                }
            }
        }
    }

    private static int shared(int[] a, int[] b) {
        int i = 0, j = 0, count = 0;
        while (i < a.length && j < b.length) {
            if (a[i] < b[j]) i++;
            else if (a[i] > b[j]) j++;
            else {
                count++;
                i++;
                j++;
            }
        }
        return count;
    }
}
