/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Comparator;
import java.util.PriorityQueue;
import org.jlinalg.stats.SklearnPca;

/** DESeq2 plotPCA selection and sample coordinates for a finite, transformed gene-by-sample assay. */
public final class Deseq2Pca {
    private Deseq2Pca() {}

    public static final int MAX_ROWS = 2_000_000;
    public static final int MAX_SAMPLES = 8192;
    public static final int MAX_ENTRIES = 20_000_000;
    private static final long MAX_SVD_ENTRIES = 2_000_000;
    private static final long MAX_SVD_WORK = 500_000_000;

    /** Selected zero-based row indices in PCA order, all variances in input order, and the unscaled PCA. */
    public record Result(int[] selected, double[] variances, SklearnPca.Fit pca) {}

    /**
     * Retain the first maxPc axes. Fractions use all singular values, including omitted axes.
     * Signs follow the largest absolute loading. Repeated singular values give nonunique axes.
     * A flat assay retains undefined (NaN) fractions and the zeroTotalVariance flag.
     */
    public static Result fit(double[][] genes, int ntop, int maxPc) {
        if (genes == null || genes.length == 0 || genes[0] == null || genes[0].length < 2)
            throw new IllegalArgumentException("Supply at least one transformed gene and two samples");
        int samples = genes[0].length;
        if (genes.length > MAX_ROWS || samples > MAX_SAMPLES || (long) genes.length * samples > MAX_ENTRIES)
            throw new IllegalArgumentException("Assay exceeds PCA limits of " + MAX_ROWS + " rows, "
                    + MAX_SAMPLES + " samples and " + MAX_ENTRIES + " entries");
        if (ntop < 1) throw new IllegalArgumentException("Use a positive ntop");
        int count = Math.min(ntop, genes.length);
        int available = Math.min(samples, count);
        if (maxPc < 1 || maxPc > available)
            throw new IllegalArgumentException("Choose a PC number from 1 to " + available);
        // A cap limits the output only. The exact SVD still computes every singular value.
        long cells = (long) samples * count;
        if (cells > MAX_SVD_ENTRIES || cells * available > MAX_SVD_WORK)
            throw new IllegalArgumentException("Dense SVD exceeds the PCA work limit. Reduce ntop or the sample count");
        long workspace = 8L * genes.length + 80 * cells + 144L * (samples + count);
        if (workspace > Runtime.getRuntime().maxMemory() / 2)
            throw new IllegalArgumentException("Insufficient heap for dense PCA. Reduce ntop or increase Java -Xmx");

        // Keep the lowest variance (last original row on a tie) at the head.
        double[] variances = new double[genes.length];
        var order = Comparator.<Integer>comparingDouble(i -> variances[i]).thenComparingInt(i -> -i);
        var top = new PriorityQueue<>(count, order);
        for (int i = 0; i < genes.length; i++) {
            double[] row = genes[i];
            if (row == null || row.length != samples)
                throw new IllegalArgumentException("Check the sample count at gene row " + (i + 1));
            double mean = refinedMean(row);
            double ss = 0;
            for (double value : row) {
                double d = value - mean;
                ss += d * d;
            }
            variances[i] = ss / (samples - 1);
            if (!Double.isFinite(variances[i]))
                throw new IllegalArgumentException("Nonfinite variance at gene row " + (i + 1)
                        + ". Supply finite transformed values and check their scale");
            if (top.size() == count) {
                if (variances[i] <= variances[top.element()]) continue;
                top.remove();
            }
            top.add(i);
        }

        int[] selected = new int[count];
        double[][] matrix = new double[samples][count];
        double[] shifts = new double[count];
        for (int j = count - 1; j >= 0; j--) {
            selected[j] = top.remove();
            double[] row = genes[selected[j]];
            // Remove the large offset first so, for example, repeated 0.1 values stay exactly flat.
            shifts[j] = refinedMean(row);
            for (int s = 0; s < samples; s++) matrix[s][j] = row[s] - shifts[j];
        }
        var pca = SklearnPca.fit(matrix, maxPc, null, SklearnPca.Orientation.FEATURE);
        for (int j = 0; j < count; j++) pca.means()[j] += shifts[j];
        requireFinite(pca.means());
        requireFinite(pca.singularValues());
        requireFinite(pca.explainedVariance());
        if (!pca.zeroTotalVariance()) requireFinite(pca.explainedVarianceRatio());
        requireFinite(pca.noiseVariance());
        for (double[] row : pca.scores()) requireFinite(row);
        for (double[] row : pca.loadings()) requireFinite(row);
        return new Result(selected, variances, pca);
    }

    // matrixStats rowVars(refine=TRUE), double path in src/rowVars_lowlevel_template.h.
    private static double refinedMean(double[] row) {
        double sum = 0;
        for (double value : row) sum += value;
        double mean = sum / row.length;
        double correction = 0;
        for (double value : row) correction += value - mean;
        return mean + correction / row.length;
    }

    private static void requireFinite(double... values) {
        for (double value : values) if (!Double.isFinite(value))
            throw new IllegalArgumentException("Nonfinite PCA output. Check the scale of the transformed assay");
    }
}
