/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Objects;

/**
 * Seurat 5.6 linear ScaleData for one cell population. Supply one row per cell
 * in the design, without an intercept. Reuse the factorization for every gene.
 */
public final class SeuratScaleData {
    public record Options(boolean center, boolean scale, double maximum, boolean useUmi) {
        public Options {
            if (!(maximum > 0)) throw new IllegalArgumentException("Use a positive scale maximum or Inf");
        }
        public static Options defaults() { return new Options(true, true, 10, false); }
    }

    /** Residuals are the inputs to scaling, including an optional shifted log transformation. */
    public record Result(double[] residuals, double[] scaled, double[] coefficients,
                         double center, double divisor, int clipped, boolean nearPerfect) {}

    private final int cells, columns;
    private final ExpressionQr qr;
    private final Options options;
    private final boolean fast;

    /** Construct one model per split. Unsplit input without covariates uses Seurat's dense fast path. */
    public SeuratScaleData(double[][] covariates, Options options, boolean split) {
        this.options = Objects.requireNonNull(options);
        if (covariates == null || covariates.length < 2 || covariates[0] == null)
            throw new IllegalArgumentException("Require at least two cells per population");
        cells = covariates.length;
        columns = covariates[0].length;
        if (columns == 0) {
            for (double[] row : covariates)
                if (row == null || row.length != 0) throw new IllegalArgumentException("Inconsistent covariate count");
            if (options.useUmi) throw new IllegalArgumentException("UMI transformation requires linear regression");
            qr = null;
        } else {
            qr = new ExpressionQr(covariates, true);
            if (qr.rank() >= cells) throw new IllegalArgumentException(
                    "Saturated design. Supply more cells or fewer independent regressors");
        }
        fast = !split && qr == null;
    }

    public int cells() { return cells; }
    public int rank() { return qr == null ? 0 : qr.rank(); }
    public int terms() { return qr == null ? 0 : columns + 1; }

    public Result apply(double[] expression) {
        if (expression == null || expression.length != cells)
            throw new IllegalArgumentException("Expression must cover the design cells in order");
        double largest = 0;
        for (double x : expression) {
            if (!Double.isFinite(x) || options.useUmi && x < 0)
                throw new IllegalArgumentException("Require finite expression and nonnegative UMI values");
            largest = Math.max(largest, Math.abs(x));
        }
        double[] y = expression.clone();
        double[] beta = qr == null ? new double[0] : qr.solve(y, true);
        double min = Double.POSITIVE_INFINITY, peak = 0;
        for (double x : y) {
            finite(x);
            min = Math.min(min, x);
            peak = Math.max(peak, Math.abs(x));
        }
        // Do not silently replace residuals with zero for an almost exact fit.
        boolean nearPerfect = qr != null && largest > 0 && peak <= 1e-12 * largest;
        if (options.useUmi)
            for (int i = 0; i < cells; i++) y[i] = Math.log1p(finite(y[i] - min));

        double sum = 0, squares = 0;
        for (double x : y) {
            if (options.center) sum += x;
            if (options.scale && fast) squares += x * x;
        }
        double center = finite(sum / cells);
        double divisor = 1;
        if (options.scale) {
            // Unsplit, unadjusted ScaleData uses raw moments. FastRowScale
            // after regression computes deviations from the supplied mean.
            if (fast) squares -= sum * sum / cells;
            else for (double x : y) {
                double v = x - center;
                squares += v * v;
            }
            divisor = finite(Math.sqrt(squares / (cells - 1)));
        }
        double[] scaled = new double[cells];
        int clipped = 0;
        if (divisor > 0) {
            double inverse = fast ? finite(1 / divisor) : 0;
            for (int i = 0; i < cells; i++) {
                double value = y[i] - center;
                value = finite(fast ? value * inverse : value / divisor);
                if (value > options.maximum) {
                    clipped++;
                    value = options.maximum;
                }
                scaled[i] = value;
            }
        }
        return new Result(y, scaled, beta, center, divisor, clipped, nearPerfect);
    }

    private static double finite(double x) {
        if (!Double.isFinite(x)) throw new IllegalArgumentException(
                "Undefined regression or scale statistic. Check magnitudes, variance and numerical cancellation");
        return x;
    }
}
