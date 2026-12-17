/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.netlib.lapack.Dgeqr2;
import org.netlib.util.intW;

/** Nested least-squares models with an intercept, fixed numeric covariates and one added score. */
final class ModelRefit {
    private ModelRefit() {}

    /** Columns are partial R² and adjusted partial R². Resample all variables together by row. */
    static ModelBootstrap.Result compute(double[] y, double[] score, double[][] covariates, int draws, int seed) {
        if (y == null || score == null || covariates == null || covariates.length > y.length - 3)
            throw new IllegalArgumentException("Supply at least three more rows than numeric covariates");
        if (draws < 1) throw new IllegalArgumentException("Use a positive bootstrap draw count");

        int n = y.length, k = covariates.length;
        double[][] columns = Arrays.copyOf(covariates, k + 2);
        columns[k] = score;
        columns[k + 1] = y;
        for (double[] column : columns) {
            if (column == null || column.length != n)
                throw new IllegalArgumentException("Align the outcome, score and every covariate by row");
            for (double v : column)
                if (!Double.isFinite(v)) throw new IllegalArgumentException("Supply only finite measurements");
        }

        var model = new Workspace(n, columns);
        double[] observed = model.fit(null);
        if (observed == null)
            throw new IllegalArgumentException("Require a full-rank design and residual outcome variation after covariate adjustment");

        int[][] samples = ModelBootstrap.resample(n, draws, seed);
        double[][] replicates = new double[draws][];
        int invalid = 0;
        for (int i = 0; i < draws; i++) {
            double[] values = model.fit(samples[i]);
            if (values == null) {
                invalid++;
                values = new double[]{Double.NaN, Double.NaN};
            }
            replicates[i] = values;
        }
        return new ModelBootstrap.Result(observed, replicates, invalid);
    }

    /** Reuse one column-major QR workspace across draws. No n-by-n projection matrices. */
    private static final class Workspace {
        private final int n;
        private final double[][] columns;
        private final double[] matrix, tau, work;
        private final intW info = new intW(0);

        Workspace(int n, double[][] columns) {
            this.n = n;
            this.columns = columns;
            matrix = new double[Math.multiplyExact(n, columns.length)];
            tau = new double[columns.length];
            work = new double[columns.length];
        }

        double[] fit(int[] sample) {
            int p = columns.length, k = p - 2;
            for (int j = 0; j < p; j++)
                if (!center(columns[j], sample, j * n)) return null;

            // Householder QR of [covariates, score, y] fits both nested models at once.
            Dgeqr2.dgeqr2(n, p, matrix, 0, n, tau, 0, work, 0, info);
            if (info.val != 0) throw new IllegalStateException("LAPACK QR failed with status " + info.val);
            // The lm.fit relative rank tolerance applies to the unit-norm design columns only.
            for (int j = 0; j <= k; j++)
                if (Math.abs(matrix[j * n + j]) < 1e-7) return null;

            // After the covariates, the last two R entries of y are the score projection
            // and the full-model residual norm (up to sign). A perfect full fit is valid.
            int offset = (k + 1) * n + k;
            double projection = matrix[offset], residual = matrix[offset + 1];
            if (Math.hypot(projection, residual) <= 16 * Math.ulp(1.0) * n) return null;
            double rss1 = residual * residual, rss0 = rss1 + projection * projection;
            int df0 = n - k - 1, df1 = df0 - 1;
            return new double[]{1 - rss1 / rss0, 1 - (rss1 / df1) / (rss0 / df0)};
        }

        // Centering absorbs the intercept. Scale by a power of two before subtracting
        // a common origin so even large offsets or very small units are representable.
        private boolean center(double[] column, int[] sample, int offset) {
            double peak = 0;
            for (int i = 0; i < n; i++) {
                double x = column[sample == null ? i : sample[i]];
                matrix[offset + i] = x;
                peak = Math.max(peak, Math.abs(x));
            }
            int shift = -Math.getExponent(peak);
            double origin = Math.scalb(matrix[offset], shift), sum = 0, correction = 0;
            for (int i = offset; i < offset + n; i++) {
                matrix[i] = Math.scalb(matrix[i], shift) - origin;
                double next = matrix[i] - correction;
                double total = sum + next;
                correction = (total - sum) - next;
                sum = total;
            }
            double mean = sum / n, ss = 0;
            for (int i = offset; i < offset + n; i++) {
                matrix[i] -= mean;
                ss += matrix[i] * matrix[i];
            }
            if (ss == 0) return false;
            double norm = Math.sqrt(ss);
            for (int i = offset; i < offset + n; i++) matrix[i] /= norm;
            return true;
        }
    }
}
