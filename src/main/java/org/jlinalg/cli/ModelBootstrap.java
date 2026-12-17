/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import jdistlib.Normal;
import org.jlinalg.mrpresso.MrPressoRandom;

/** Ordinary row resampling for fixed measurements and one or two paired predictions. */
final class ModelBootstrap {
    private ModelBootstrap() {}

    // Each row has r1, r1² and, when paired, r2, r2², r1-r2 and r1²-r2².
    record Result(double[] observed, double[][] replicates, int invalid) {}

    static Result compute(double[] y, double[] first, double[] second, int draws, int seed) {
        if (y == null || first == null || y.length < 3 || first.length != y.length
                || (second != null && second.length != y.length))
            throw new IllegalArgumentException("Supply at least three aligned observations for every series");
        if (draws < 1) throw new IllegalArgumentException("Use a positive bootstrap draw count");
        var rng = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        boolean paired = second != null;
        double[] outcome = scaled(y), a = scaled(first), b = paired ? scaled(second) : null;
        var observed = new Moments();
        for (int i = 0; i < y.length; i++) observed.add(outcome[i], a[i], paired ? b[i] : 0);
        double[] original = observed.values(paired);
        if (Double.isNaN(original[0]))
            throw new IllegalArgumentException("A constant observed series has no Pearson correlation");

        // R boot::ordinary.array fills a draws-by-n matrix by column. Consume in that
        // order and update centered sums to avoid materializing the whole index matrix.
        var samples = new Moments[draws];
        Arrays.setAll(samples, i -> new Moments());
        for (int col = 0; col < y.length; col++) {
            for (var sample : samples) {
                int i = rng.sampleIndex(y.length);
                sample.add(outcome[i], a[i], paired ? b[i] : 0);
            }
        }
        int invalid = 0;
        double[][] results = new double[draws][];
        for (int i = 0; i < draws; i++) {
            results[i] = samples[i].values(paired);
            if (Double.isNaN(results[i][0])) invalid++;
        }
        return new Result(original, results, invalid);
    }

    /**
     * Paired changes in r (fixed residuals) and r² (refitted residuals), relative to x.
     * Only the single-covariate, full-rank model x ~ 1 + covariate is supported.
     * A constant covariate or numerically exact fit invalidates the pair, with no
     * intercept-only fallback. Both contrasts use the same ordinary bootstrap rows.
     */
    static Result residual(double[] y, double[] x, double[] covariate, int draws, int seed) {
        if (y == null || x == null || covariate == null || y.length < 3
                || x.length != y.length || covariate.length != y.length)
            throw new IllegalArgumentException("Supply at least three aligned observations for every series");
        if (draws < 1) throw new IllegalArgumentException("Use a positive bootstrap draw count");
        double[] outcome = scaled(y), predictor = scaled(x), z = scaled(covariate);
        double[] fixed = new double[y.length];
        double[] observed = residualDelta(outcome, predictor, z, null, fixed);
        if (Double.isNaN(observed[0]))
            throw new IllegalArgumentException("Require varying outcome and predictor, a full-rank covariate "
                    + "and nonconstant residuals");
        int[][] rows = resample(y.length, draws, seed);
        double[][] results = new double[draws][];
        int invalid = 0;
        for (int d = 0; d < draws; d++) {
            results[d] = residualDelta(outcome, predictor, z, rows[d], fixed);
            if (Double.isNaN(results[d][0])) invalid++;
        }
        return new Result(observed, results, invalid);
    }

    private static double[] residualDelta(double[] y, double[] x, double[] z, int[] rows, double[] fixed) {
        var fit = new Moments();
        for (int j = 0; j < y.length; j++) {
            int i = rows == null ? j : rows[j];
            fit.add(x[i], z[i], 0);
        }
        if (fit.aa == 0 || fit.yy == 0) return new double[]{Double.NaN, Double.NaN};
        double slope = fit.ya / fit.aa;
        var original = new Moments();
        var refit = new Moments();
        for (int j = 0; j < y.length; j++) {
            int i = rows == null ? j : rows[j];
            // First-row centering changes only the intercept, which cancels in cor().
            double e = Math.fma(-slope, z[i] - fit.a0, x[i] - fit.y0);
            if (rows == null) fixed[i] = e;
            original.add(y[i], x[i], fixed[i]);
            refit.add(y[i], e, 0);
        }
        // Do not turn roundoff left by an exact linear relationship into signal.
        double floor = 64 * Math.ulp(1.0);
        if (!(refit.aa > floor * floor * fit.yy) || !(original.bb > floor * floor * fit.yy))
            return new double[]{Double.NaN, Double.NaN};
        double[] base = original.values(true);
        double[] adjusted = refit.values(false);
        double dr = base[2] - base[0], dr2 = adjusted[1] - base[1];
        if (!Double.isFinite(dr) || !Double.isFinite(dr2)) return new double[]{Double.NaN, Double.NaN};
        return new double[]{dr, dr2};
    }

    /** R boot ordinary indices, materialized only when a refit needs the complete sample. */
    static int[][] resample(int n, int draws, int seed) {
        if (n < 1 || draws < 1) throw new IllegalArgumentException("Require a positive row count and draw count");
        var rng = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
        int[][] positions = new int[draws][n];
        for (int col = 0; col < n; col++)
            for (int[] draw : positions) draw[col] = rng.sampleIndex(n);
        return positions;
    }

    // Exact power-of-two scaling avoids overflow for large finite measurements.
    private static double[] scaled(double[] series) {
        double peak = 0;
        for (double v : series) {
            if (!Double.isFinite(v)) throw new IllegalArgumentException("Supply only finite measurements");
            peak = Math.max(peak, Math.abs(v));
        }
        int shift = -Math.getExponent(peak);
        double[] result = new double[series.length];
        for (int i = 0; i < result.length; i++) result[i] = Math.scalb(series[i], shift);
        return result;
    }

    private static final class Moments {
        private int n;
        private double y0, a0, b0, my, ma, mb, yy, aa, bb, ya, yb;

        void add(double y, double a, double b) {
            if (++n == 1) {
                y0 = y;
                a0 = a;
                b0 = b;
                return;
            }
            // Center each draw on its first observation before updating its means.
            double dy = (y - y0) - my, da = (a - a0) - ma, db = (b - b0) - mb;
            double w = (n - 1.0) / n;
            yy += w * dy * dy;
            aa += w * da * da;
            bb += w * db * db;
            ya += w * dy * da;
            yb += w * dy * db;
            my += dy / n;
            ma += da / n;
            mb += db / n;
        }

        double[] values(boolean paired) {
            if (yy == 0 || aa == 0 || (paired && bb == 0)) {
                double[] missing = new double[paired ? 6 : 2];
                Arrays.fill(missing, Double.NaN);
                return missing;
            }
            double r1 = correlation(ya, aa);
            if (!paired) return new double[]{r1, r1 * r1};
            double r2 = correlation(yb, bb);
            return new double[]{r1, r1 * r1, r2, r2 * r2, r1 - r2, r1 * r1 - r2 * r2};
        }

        private double correlation(double cross, double square) {
            return Math.max(-1, Math.min(1, cross / (Math.sqrt(yy) * Math.sqrt(square))));
        }
    }

    /** Percentile limits on the normal quantile scale, as in boot::norm.inter. */
    static double[] percentile(double[] replicates, double confidence) {
        if (replicates == null || !(confidence > 0 && confidence < 1))
            throw new IllegalArgumentException("Supply replicate values and confidence strictly between 0 and 1");
        double[] sorted = Arrays.stream(replicates).filter(Double::isFinite).sorted().toArray();
        if (sorted.length == 0) return new double[]{Double.NaN, Double.NaN};
        return new double[]{limit(sorted, (1 - confidence) / 2), limit(sorted, (1 + confidence) / 2)};
    }

    private static double limit(double[] sorted, double probability) {
        double size = sorted.length + 1.0, rank = probability * size;
        if (rank <= 1) return sorted[0];
        if (rank >= sorted.length) return sorted[sorted.length - 1];
        int k = (int) rank;
        if (rank == k) return sorted[k - 1];
        double lo = Normal.quantile(k / size, 0, 1, true, false);
        double hi = Normal.quantile((k + 1) / size, 0, 1, true, false);
        double w = (Normal.quantile(probability, 0, 1, true, false) - lo) / (hi - lo);
        return sorted[k - 1] + w * (sorted[k] - sorted[k - 1]);
    }
}
