/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;
import java.util.HashSet;

/** One-way Seurat PCA projection for a matched, ordered feature panel. Cells are rows. */
public final class SeuratTransferProjection {
    private SeuratTransferProjection() {}

    public enum Layer { SCT, LOG }
    public enum Basis { GRAM, EXACT, SAVED }
    public record Result(double[][] reference, double[][] query, double[][] loadings, int[] retained) {}

    /**
     * Log-normalized data use reference statistics for both sets. SCT query residuals are
     * projected without another centering or scaling step. For a saved basis, supply the
     * original unnormalized scores and ordered loadings. Component numbers are one-based.
     */
    public static Result project(double[][] reference, double[][] query, Layer layer, Basis basis,
                                 int[] components, double[][] scores, double[][] loadings) {
        if (layer == null || basis == null || components == null || components.length == 0)
            throw new IllegalArgumentException("Select a layer, PCA basis and components");
        int width = check(reference, layer == Layer.LOG);
        if (check(query, layer == Layer.LOG) != width)
            throw new IllegalArgumentException("Match the reference and query panel");
        int max = 0;
        var seen = new HashSet<Integer>();
        for (int d : components) {
            if (d < 1 || !seen.add(d)) throw new IllegalArgumentException("Use distinct positive PC numbers");
            max = Math.max(max, d);
        }
        if (max >= Math.min(reference.length, query.length))
            throw new IllegalArgumentException("Keep PC numbers below both cell counts");
        int[] keep = new int[width];
        int n = 0;
        for (int j = 0; j < width; j++)
            if (basis == Basis.SAVED || SeuratIntegration.varies(reference, j)) keep[n++] = j;
        keep = Arrays.copyOf(keep, n);
        if (n < max || (basis == Basis.GRAM && n == max))
            throw new IllegalArgumentException("Choose fewer dimensions or add variable reference features");
        if (basis == Basis.SAVED) {
            int columns = check(scores, false);
            if (columns < max || scores.length != reference.length || check(loadings, false) != columns
                    || loadings.length != width)
                throw new IllegalArgumentException("Match saved PC rows, columns and features");
        } else {
            if (scores != null || loadings != null) throw new IllegalArgumentException("Select a saved basis to supply PCs");
            // Allow for the thin SVD factors and workspace as well as the panel.
            double bytes = 8.0 * n * (8.0 * reference.length + 2.0 * query.length + 4.0 * Math.min(n,reference.length));
            if (bytes > Runtime.getRuntime().maxMemory() * 0.8)
                throw new IllegalArgumentException("Dense PCA exceeds the heap estimate. Use saved PCs and loadings or increase -Xmx");
            double[][] ref = layer == Layer.LOG ? SeuratIntegration.scale(reference, keep)
                    : SeuratSctIntegration.panel(reference, keep, false);
            // Dense EigenGramPCA is uncentered. Compute its equivalent right singular vectors
            // without forming the Gram matrix. prcomp centers after scaling and clipping.
            var pca = SeuratIntegration.decompose(ref, max, basis == Basis.EXACT, components);
            scores = pca.scores();
            loadings = pca.loadings();
        }
        double[][] refScores = select(scores, components);
        double[][] basisRows = select(loadings, components);
        double[][] q = SeuratSctIntegration.panel(query, keep, false);
        if (layer == Layer.LOG) {
            for (int j = 0; j < n; j++) {
                int gene = keep[j];
                double sum = 0, ss = 0;
                for (double[] row : reference) sum += row[gene];
                double mean = sum / reference.length;
                for (double[] row : reference) {
                    double diff = row[gene] - mean;
                    ss += diff * diff;
                }
                double sd = Math.sqrt(ss / (reference.length - 1));
                if (!Double.isFinite(sd)) throw new IllegalArgumentException("Nonfinite reference standard deviation");
                if (sd == 0) sd = 1;
                for (double[] row : q) row[j] = Math.min(10, (row[j] - mean) / sd);
            }
        }
        double[][] projected = SeuratIntegration.project(q, basisRows);
        check(projected, false);
        return new Result(refScores, projected, basisRows, keep);
    }

    private static double[][] select(double[][] values, int[] components) {
        double[][] selected = new double[values.length][components.length];
        for (int i = 0; i < values.length; i++)
            for (int j = 0; j < components.length; j++)
                selected[i][j] = values[i][components[j] - 1];
        return selected;
    }

    private static int check(double[][] matrix, boolean nonnegative) {
        if (matrix == null || matrix.length == 0 || matrix[0] == null || matrix[0].length == 0)
            throw new IllegalArgumentException("Supply a nonempty expression or PCA matrix");
        for (double[] row : matrix) {
            if (row == null || row.length != matrix[0].length)
                throw new IllegalArgumentException("Match matrix row lengths");
            for (double v : row) {
                if (!Double.isFinite(v)) throw new IllegalArgumentException("Nonfinite projection input or output");
                if (nonnegative && v < 0)
                    throw new IllegalArgumentException("Log-normalized expression must be nonnegative. Check the selected layer");
            }
        }
        return matrix[0].length;
    }
}
