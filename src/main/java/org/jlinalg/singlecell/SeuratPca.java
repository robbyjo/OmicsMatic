/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Arrays;

/** Dense, variance-weighted Seurat PCA on a supplied scale.data layer, with cells in rows. */
public final class SeuratPca {
    private SeuratPca() {}

    /**
     * Retained feature indices are zero-based and in input order. Means describe those features
     * even in uncentered mode. The selected standard deviations are singular values divided by
     * sqrt(cells - 1). Total variance always sums the centered sample variances of all features.
     */
    public record Result(double[][] scores, double[][] loadings, int[] retained, double[] means,
                         double[] stdev, double totalVariance) {}

    /**
     * Select distinct one-based PCs in the requested order. Centering reproduces the prcomp
     * convention. Without centering this solves the SVD targeted by the default IRLBA route
     * using the same dense solver as integration. No additional feature scaling is applied.
     */
    public static Result fit(double[][] cellsByFeature, int[] components, boolean center) {
        if (cellsByFeature == null || cellsByFeature.length < 2 || cellsByFeature[0] == null
                || cellsByFeature[0].length == 0)
            throw new IllegalArgumentException("Supply at least two cells and one scaled feature");
        int cells = cellsByFeature.length, width = cellsByFeature[0].length;
        if (components == null || components.length == 0)
            throw new IllegalArgumentException("Select at least one PC");
        int max = 0;
        boolean[] seen = new boolean[Math.min(cells - (center ? 1 : 0), width)];
        for (int d : components) {
            if (d < 1 || d > seen.length || seen[d-1])
                throw new IllegalArgumentException("Use distinct PC numbers from 1 through " + seen.length);
            seen[d-1] = true;
            max = Math.max(max, d);
        }
        for (double[] row : cellsByFeature) {
            if (row == null || row.length != width)
                throw new IllegalArgumentException("Supply the same number of features for every cell");
            for (double value : row)
                if (!Double.isFinite(value))
                    throw new IllegalArgumentException("Supply finite scaled values for PCA");
        }

        int[] retained = new int[width];
        int count = 0;
        for (int j = 0; j < width; j++)
            if (SeuratIntegration.varies(cellsByFeature, j)) retained[count++] = j;
        if (count < max)
            throw new IllegalArgumentException("Only " + count + " nonconstant features remain. "
                    + "Reduce the requested PC numbers or check the scaled layer");
        if (count != width) retained = Arrays.copyOf(retained, count);

        // Include the input, filtered panel, solver workspace, thin factors and score matrices.
        double bytes = 8.0 * cells * width + 8.0 * count * (7.0 * cells + 4.0 * Math.min(cells, count))
                + 192.0 * (cells + (double) count);
        if (bytes > Runtime.getRuntime().maxMemory() * 0.8)
            throw new IllegalArgumentException("Dense PCA exceeds the heap estimate. Reduce the panel or increase -Xmx");

        double[][] panel = cellsByFeature;
        if (count != width) {
            panel = new double[cells][count];
            for (int i = 0; i < cells; i++)
                for (int j = 0; j < count; j++) panel[i][j] = cellsByFeature[i][retained[j]];
        }
        double[] means = new double[count];
        for (double[] row : panel)
            for (int j = 0; j < count; j++) means[j] += row[j];
        for (int j = 0; j < count; j++) means[j] /= cells;
        double[] ss = new double[count];
        double energy = 0;
        for (double[] row : panel) {
            for (int j = 0; j < count; j++) {
                double delta = row[j] - means[j];
                ss[j] += delta * delta;
                if (!center) energy += row[j] * row[j];
            }
        }
        double total = 0;
        for (double sum : ss) {
            double variance = sum / (cells - 1);
            if (!(variance > 0 && Double.isFinite(variance)))
                throw new IllegalArgumentException("Feature variance outside numeric range. Check the scaled layer");
            total += variance;
        }
        if (!Double.isFinite(total) || !Double.isFinite(energy))
            throw new IllegalArgumentException("PCA input outside numeric range. Check the scaled layer");

        var basis = SeuratIntegration.decompose(panel, max, center, components);
        double[][] scores = select(basis.scores(), components);
        double[][] loadings = select(basis.loadings(), components);
        double[] stdev = new double[components.length];
        for (double[] row : scores)
            for (int j = 0; j < components.length; j++) stdev[j] = Math.hypot(stdev[j], row[j]);
        for (int j = 0; j < components.length; j++) {
            stdev[j] /= Math.sqrt(cells - 1);
            if (!(stdev[j] > 0 && Double.isFinite(stdev[j])))
                throw new IllegalArgumentException("Invalid PC deviation. Check scaled values and numerical rank");
        }
        return new Result(scores, loadings, retained, means, stdev, total);
    }

    private static double[][] select(double[][] matrix, int[] components) {
        boolean ordered = matrix[0].length == components.length;
        for (int i = 0; i < components.length; i++) ordered &= components[i] == i + 1;
        if (ordered) return matrix;
        double[][] result = new double[matrix.length][components.length];
        for (int i = 0; i < matrix.length; i++)
            for (int j = 0; j < components.length; j++) result[i][j] = matrix[i][components[j]-1];
        return result;
    }
}
