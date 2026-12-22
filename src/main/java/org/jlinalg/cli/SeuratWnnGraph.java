/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Inverted neighbor lists for sparse Jaccard overlaps and the two final graphs. */
final class SeuratWnnGraph {
    private final int[][] neighbors;
    private final int[][] reverse;
    private final int[] shared;
    private final int[] touched;
    private int size;
    private final int k;

    SeuratWnnGraph(int[][] neighbors) {
        this.neighbors = neighbors;
        int n = neighbors.length;
        k = neighbors[0].length;
        shared = new int[n];
        touched = new int[n];
        reverse = new int[n][];
        for (int[] row : neighbors) for (int v : row) shared[v]++;
        for (int v=0; v<n; v++) reverse[v] = new int[shared[v]];
        for (int i=0; i<n; i++) for (int v : neighbors[i]) reverse[v][--shared[v]] = i;
    }

    private void count(int v) {
        if (shared[v]++ == 0) touched[size++] = v;
    }

    private void overlap(int i) {
        for (int v : neighbors[i]) for (int u : reverse[v]) count(u);
    }

    private void clear() {
        while (size > 0) shared[touched[--size]] = 0;
    }

    // Seurat 5.6.0 includes the whole tie at the kth lowest positive
    // Jaccard value, then takes the largest k distances across that pool.
    // Overlap and Jaccard have the same order for equal neighborhood sizes.
    double[] bandwidth(double[][] x, double[] nearest, double scale, List<String> ids) throws IOException {
        int n = x.length;
        int[] hist = new int[k+1];
        double[] buffer = new double[n];
        double[] sigma = new double[n];
        for (int i=0; i<n; i++) {
            overlap(i);
            Arrays.fill(hist, 0);
            for (int j=0; j<size; j++) hist[shared[touched[j]]]++;
            int take = Math.min(k, size);
            int end = 0, total = 0;
            while (total < take) total += hist[++end];
            int p = 0;
            for (int j=0; j<size; j++) {
                int v = touched[j];
                if (shared[v] <= end)
                    buffer[p++] = Math.max(0, SeuratWnn.distance(x[i],x[v]) - nearest[i]);
            }
            Arrays.sort(buffer, 0, p);
            double sum = 0;
            for (int j=p-take; j<p; j++) sum += buffer[j];
            sigma[i] = sum/take * scale;
            if (!(sigma[i] > 0) || !Double.isFinite(sigma[i]))
                throw new IOException("Invalid kernel width for " + ids.get(i)
                        + ". Check duplicate coordinates, k, search ranks and scale.");
            clear();
        }
        return sigma;
    }

    void write(Path dir, List<String> ids, double prune, Map<String,Object> manifest) throws IOException {
        long knn = 0, snn = 0;
        try (var w = VariantScoreAnalysis.output(dir, "wknn.tsv", "cell", "neighbor", "weight");
             var s = VariantScoreAnalysis.output(dir, "wsnn.tsv", "cell", "neighbor", "weight")) {
            for (int i=0; i<neighbors.length; i++) {
                count(i);
                for (int v : neighbors[i]) count(v);
                for (int v : reverse[i]) count(v);
                Arrays.sort(touched, 0, size);
                for (int j=0; j<size; j++) {
                    w.printRecord(ids.get(i), ids.get(touched[j]), 1);
                    knn++;
                }
                clear();
                overlap(i);
                Arrays.sort(touched, 0, size);
                for (int j=0; j<size; j++) {
                    int v = touched[j];
                    double weight = shared[v] / (2.0*k - shared[v]);
                    if (weight >= prune) {
                        s.printRecord(ids.get(i), ids.get(v), weight);
                        snn++;
                    }
                }
                clear();
            }
        }
        manifest.put("wknn_nonzero",knn);
        manifest.put("wsnn_nonzero",snn);
    }
}
