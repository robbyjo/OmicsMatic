/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;

/**
 * Complete-data least squares following limma 3.68.5 lmFit, lm.series
 * and contrasts.fit (Gordon Smyth). The design includes any intercept.
 * Matrix precision weights are fitted separately for each feature.
 */
public final class LimmaLinearFit {
    private LimmaLinearFit() {}

    /** Caller-owned arrays. Coefficients and unscaled standard errors are feature by test. */
    public record Result(double[][] coefficients, double[][] unscaled, double[] variances,
                         double[] averages, double[][] correlation, int residualDf) {}

    /**
     * @param expression finite feature-by-sample measurements
     * @param design full-rank sample-by-coefficient model matrix
     * @param weights positive feature-by-sample precision weights, or null for ordinary least squares
     * @param contrasts coefficient-by-test matrix with independent columns, or null for all coefficients
     * @return residual variances, unweighted means, effects and their common test correlation
     */
    public static Result fit(double[][] expression, double[][] design,
                             double[][] weights, double[][] contrasts) {
        return fit(expression, design, weights, contrasts, null);
    }

    /** Apply the specified subject correlation after precision weighting. */
    public static Result fit(double[][] expression, double[][] design,
                             double[][] weights, double[][] contrasts, LimmaBlock block) {
        int n = width(expression, "expression");
        int p = width(design, "design");
        int genes = expression.length;
        if (design.length != n || n <= p)
            throw new IllegalArgumentException("Supply one design row per sample and positive residual df");
        if (weights != null && (weights.length != genes || width(weights, "weights") != n))
            throw new IllegalArgumentException("Weights must match the expression matrix");
        if (contrasts != null && (contrasts.length != p || width(contrasts, "contrasts") > p
                || new ExpressionQr(contrasts, false).rank() != contrasts[0].length))
            throw new IllegalArgumentException("Supply one contrast row per coefficient and independent columns");

        double[][] commonDesign = design;
        if (block != null) {
            commonDesign = Arrays.stream(design).map(double[]::clone).toArray(double[][]::new);
            block.whiten(commonDesign);
        }
        ExpressionQr common = new ExpressionQr(commonDesign, false);
        if (common.rank() != p) throw new IllegalArgumentException("Design must have full column rank");
        // With B = R^-1, B B' is cov.coefficients. The rows of C' B
        // therefore factor the contrast covariance without forming X' X.
        double[][] base = common.inverseR();
        double[][] factor = contrasts == null ? base : project(base, contrasts, null);
        double[] errors = lengths(factor);
        normalize(factor, errors);
        double[][] correlation = correlations(factor);
        if (weights != null && contrasts != null) {
            // limma uses common unweighted correlations with each feature's
            // weighted marginal errors. Replacing this by a weighted refit
            // of the contrasts changes results for nonorthogonal designs.
            normalize(base, lengths(base));
            if (orthogonal(base, contrasts)) {
                for (int i = 0; i < p; i++) {
                    Arrays.fill(base[i], 0);
                    base[i][i] = 1;
                }
            }
        }

        double[][] beta = new double[genes][], se = new double[genes][];
        double[] variance = new double[genes], average = new double[genes];
        double[][] scaled = weights == null ? null : new double[n][p];
        for (int g = 0; g < genes; g++) {
            double[] y = expression[g].clone();
            average[g] = finite(Arrays.stream(y).average().orElseThrow());
            ExpressionQr qr = common;
            if (weights == null) {
                if (block != null) block.whiten(y);
                se[g] = errors.clone();
            } else {
                for (int i = 0; i < n; i++) {
                    if (!(weights[g][i] > 0))
                        throw new IllegalArgumentException("Require positive weights at feature " + (g + 1));
                    if (block != null && weights[g][i] < 1e-15)
                        throw new IllegalArgumentException("Blocked fits need weights of at least 1e-15");
                    double root = Math.sqrt(weights[g][i]);
                    y[i] = finite(y[i] * root);
                    for (int j = 0; j < p; j++) scaled[i][j] = finite(design[i][j] * root);
                }
                if (block != null) {
                    block.whiten(y);
                    block.whiten(scaled);
                }
                qr = new ExpressionQr(scaled, false);
                if (qr.rank() != p)
                    throw new IllegalArgumentException("Weighted design loses rank at feature " + (g + 1));
                double[] marginal = lengths(qr.inverseR());
                se[g] = contrasts == null ? marginal : lengths(project(base, contrasts, marginal));
            }
            double[] coefficients = qr.solve(y, false);
            beta[g] = contrasts == null ? coefficients : effects(coefficients, contrasts);
            // The triangular solve leaves the residual coordinates of Q'y untouched.
            double rss = 0;
            for (int i = p; i < n; i++) rss += y[i] * y[i];
            double sigma = Math.sqrt(finite(rss) / (n - p));
            variance[g] = sigma * sigma;
        }
        return new Result(beta, se, variance, average, correlation, n - p);
    }

    static int width(double[][] data, String name) {
        if (data == null || data.length == 0 || data[0] == null || data[0].length == 0)
            throw new IllegalArgumentException("Expected a nonempty " + name + " matrix");
        int n = data[0].length;
        for (int i = 0; i < data.length; i++) {
            if (data[i] == null || data[i].length != n)
                throw new IllegalArgumentException("Inconsistent " + name + " width at row " + (i + 1));
            for (double v : data[i]) if (!Double.isFinite(v))
                throw new IllegalArgumentException("Nonfinite " + name + " value at row " + (i + 1));
        }
        return n;
    }

    private static double[] effects(double[] beta, double[][] c) {
        double[] result = new double[c[0].length];
        for (int j = 0; j < result.length; j++) {
            double sum = 0;
            for (int k = 0; k < beta.length; k++) sum += beta[k] * c[k][j];
            result[j] = finite(sum);
        }
        return result;
    }

    // C' diag(scale) B. A null scale denotes the identity.
    private static double[][] project(double[][] b, double[][] c, double[] scale) {
        double[][] result = new double[c[0].length][b.length];
        for (int j = 0; j < result.length; j++) {
            for (int k = 0; k < b.length; k++) {
                if (c[k][j] == 0) continue;
                double multiplier = scale == null ? c[k][j] : scale[k] * c[k][j];
                for (int i = k; i < b.length; i++) result[j][i] += multiplier * b[k][i];
            }
        }
        return result;
    }

    private static double[] lengths(double[][] factor) {
        double[] lengths = new double[factor.length];
        for (int i = 0; i < lengths.length; i++) {
            lengths[i] = finite(Math.sqrt(dot(factor[i], factor[i])));
            if (lengths[i] == 0)
                throw new IllegalArgumentException("Zero unscaled standard error. Check design and scales");
        }
        return lengths;
    }

    private static void normalize(double[][] factor, double[] lengths) {
        for (int i = 0; i < factor.length; i++)
            for (int j = 0; j < factor[i].length; j++) factor[i][j] /= lengths[i];
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int j = 0; j < a.length; j++) sum += a[j] * b[j];
        return sum;
    }

    // contrasts.fit checks orthogonality after dropping unused design terms.
    private static boolean orthogonal(double[][] factor, double[][] contrasts) {
        boolean[] used = new boolean[factor.length];
        for (int i = 0; i < factor.length; i++) {
            for (double v : contrasts[i]) if (v != 0) used[i] = true;
            if (!used[i]) continue;
            for (int j = 0; j < i; j++)
                if (used[j] && Math.abs(dot(factor[i], factor[j])) >= 1e-14) return false;
        }
        return true;
    }

    private static double[][] correlations(double[][] factor) {
        double[][] result = new double[factor.length][factor.length];
        for (int i = 0; i < factor.length; i++) {
            result[i][i] = 1;
            for (int j = 0; j < i; j++)
                result[i][j] = result[j][i] = finite(dot(factor[i], factor[j]));
        }
        return result;
    }

    private static double finite(double value) {
        if (!Double.isFinite(value))
            throw new IllegalArgumentException("Numeric overflow. Check measurement, model and weight scales");
        return value;
    }
}
