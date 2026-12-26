/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.*;
import org.jlinalg.loess.LoessInterpolation;

/** Sparse, single-threaded Seurat 5.1.0 or 5.6.0 VST for a single counts layer. */
public final class SeuratVariableFeatures {
    private SeuratVariableFeatures() {}

    public enum Profile { SEURAT_5_1_0, SEURAT_5_6_0 }

    /** Input order is retained. R uses NA for a feature outside the selected ranks. */
    public record Feature(double mean, double variance, double expected, double standardized, int rank) {}
    public record Result(List<Feature> features, int nonconstant, int recomputed, int singularFits,
                         double span, double clip) {
        public Result { features = List.copyOf(features); }
    }

    public static Result fit(SeuratPreprocessing.Matrix counts, int nfeatures, double span, double clip) {
        return fit(counts.features().size(), counts.columnPointers(), counts.rowIndices(), counts.values(),
                nfeatures, span, clip);
    }

    /**
     * Zero-based compressed sparse columns, in observation order. Use sqrt(number of cells)
     * for the default clip. Values in a row are accumulated in the original column order.
     */
    public static Result fit(int genes, int[] pointers, int[] rows, double[] values,
                             int nfeatures, double span, double clip) {
        try {
            return fit(genes, pointers, rows, values, nfeatures, span, clip, null);
        } catch (IOException ex) {
            throw new UncheckedIOException(ex);
        }
    }

    /** Return positive expected variances in the same order as these nonconstant rows. */
    @FunctionalInterface
    public interface Trend {
        double[] fit(double[] means, double[] variances, double span) throws IOException;
    }

    /** A null trend selects the native interpolated quadratic LOESS fit. */
    public static Result fit(int genes, int[] pointers, int[] rows, double[] values,
                             int nfeatures, double span, double clip, Trend trend) throws IOException {
        return fit(genes, pointers, rows, values, nfeatures, span, clip, trend, Profile.SEURAT_5_6_0);
    }

    /** Use the version-specific order of operations for the clipped standardized variance. */
    public static Result fit(int genes, int[] pointers, int[] rows, double[] values,
                             int nfeatures, double span, double clip, Trend trend, Profile profile) throws IOException {
        Objects.requireNonNull(profile, "Choose a Seurat VST profile");
        int cells = pointers.length - 1;
        if (genes < 1 || cells < 2 || nfeatures < 1 || !(span > 0 && span <= 1)
                || !(clip > 0) || !Double.isFinite(clip))
            throw new IllegalArgumentException("Require features, at least two cells, a positive selection size,"
                    + " span in (0,1] and a positive finite clip");
        if (rows.length != values.length || pointers[0] != 0 || pointers[cells] != values.length)
            throw new IllegalArgumentException("Inconsistent sparse counts");
        int take = Math.min(genes, nfeatures);
        int[] stored = new int[genes];
        double[] mu = new double[genes], variance = new double[genes];
        for (int c = 0; c < cells; c++) {
            if (pointers[c] > pointers[c+1] || pointers[c+1] > rows.length)
                throw new IllegalArgumentException("Invalid sparse column pointers");
            int previous = -1;
            for (int i = pointers[c]; i < pointers[c+1]; i++) {
                int g = rows[i];
                if (g <= previous || g >= genes || values[i] < 0 || !Double.isFinite(values[i]))
                    throw new IllegalArgumentException("Use nonnegative finite counts with sorted unique rows per cell");
                previous = g;
                stored[g]++;
                mu[g] += values[i];
            }
        }
        for (int g = 0; g < genes; g++) mu[g] /= cells;
        for (int i = 0; i < values.length; i++) {
            int g = rows[i];
            variance[g] += square(values[i] - mu[g]);
        }
        int varying = 0;
        for (int g = 0; g < genes; g++) {
            variance[g] = (variance[g] + (cells - stored[g]) * square(mu[g])) / (cells - 1);
            if (!Double.isFinite(variance[g]) || !Double.isFinite(mu[g]))
                throw new IllegalArgumentException("Nonfinite count moments. Inspect the count scale");
            if (variance[g] > 0) varying++;
        }
        if (varying < 3 || Math.floor(varying * span + 1e-5) < 3)
            throw new IllegalArgumentException("Too few nonconstant genes for quadratic LOESS. Check counts and span");
        double[] x = new double[varying], y = new double[varying];
        for (int g = 0, j = 0; g < genes; g++) {
            if (variance[g] > 0) {
                x[j] = mu[g];
                y[j++] = variance[g];
            }
        }
        int singularFits = -1;
        double[] fitted;
        if (trend == null) {
            for (int j = 0; j < varying; j++) {
                x[j] = Math.log10(x[j]);
                y[j] = Math.log10(y[j]);
            }
            var model = LoessInterpolation.fit(x, y, span);
            singularFits = model.singularFits();
            fitted = model.fitted();
            for (int j = 0; j < varying; j++) fitted[j] = Math.pow(10, fitted[j]);
        } else {
            fitted = trend.fit(x, y, span);
            if (fitted == null || fitted.length != varying)
                throw new IOException("Expected one fitted variance per varying gene");
        }
        double[] expected = new double[genes], sd = new double[genes];
        double[] score = new double[genes];
        for (int g = 0, j = 0; g < genes; g++) {
            if (variance[g] == 0) continue;
            expected[g] = fitted[j++];
            if (!Double.isFinite(expected[g]) || expected[g] <= 0)
                throw new IllegalArgumentException("Invalid fitted variance. Check LOESS neighborhoods and count scale");
            sd[g] = Math.sqrt(expected[g]);
        }
        Integer[] order = new Integer[genes];
        for (int g = 0; g < genes; g++) order[g] = g;
        Comparator<Integer> byScore = Comparator.<Integer>comparingDouble(g -> score[g]).reversed()
                .thenComparingInt(g -> g);
        boolean[] redo = new boolean[genes];
        int recomputed = 0;
        if (profile == Profile.SEURAT_5_1_0) {
            // Compute every row directly. Division precedes squaring and implicit zeros come last.
            Arrays.fill(redo, true);
        } else {
            double[] inv = new double[genes], zero = new double[genes], threshold = new double[genes];
            for (int g = 0; g < genes; g++) {
                if (sd[g] == 0) continue;
                inv[g] = 1 / sd[g];
                zero[g] = square(mu[g] * inv[g]);
                threshold[g] = mu[g] + clip * sd[g];
                score[g] = zero[g] * cells;
            }
            for (int i = 0; i < values.length; i++) {
                int g = rows[i];
                if (sd[g] == 0) continue;
                double z = values[i] > threshold[g] ? clip : (values[i] - mu[g]) * inv[g];
                score[g] += square(z) - zero[g];
            }
            for (int g = 0; g < genes; g++) {
                score[g] /= cells - 1;
            }
            Arrays.sort(order, byScore);
            // Seurat recalculates near ties and the selection boundary with the legacy arithmetic.
            for (int i = 1; i < Math.min(genes, (long) take + 500); i++) {
                if (Math.abs(score[order[i]] - score[order[i-1]]) <= 1e-10)
                    redo[order[i]] = redo[order[i-1]] = true;
            }
            for (int i = Math.max(0, take - 101); i < Math.min(genes, (long) take + 100); i++)
                redo[order[i]] = true;
            for (int g = 0; g < genes; g++) {
                if (redo[g]) {
                    score[g] = 0;
                    recomputed++;
                }
            }
        }
        for (int i = 0; i < values.length; i++) {
            int g = rows[i];
            if (redo[g] && sd[g] > 0)
                score[g] += square(Math.min(clip, (values[i] - mu[g]) / sd[g]));
        }
        for (int g = 0; g < genes; g++) {
            if (redo[g] && sd[g] > 0)
                score[g] = (score[g] + square(mu[g] / sd[g]) * (cells - stored[g])) / (cells - 1);
            if (!Double.isFinite(score[g]))
                throw new IllegalArgumentException("Nonfinite standardized variance. Inspect input and fitted variances");
        }
        Arrays.sort(order, byScore);
        int[] ranks = new int[genes];
        for (int i = 0; i < take; i++) ranks[order[i]] = i + 1;
        List<Feature> features = new ArrayList<>(genes);
        for (int g = 0; g < genes; g++)
            features.add(new Feature(mu[g], variance[g], expected[g], score[g], ranks[g]));
        return new Result(features, varying, recomputed, singularFits, span, clip);
    }

    private static double square(double value) { return value * value; }
}
