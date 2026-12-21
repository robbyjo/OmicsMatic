/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import jdistlib.T;

/** Additive cis regressions with an intercept and nested prefixes of a supplied factor matrix. */
final class PeerGridRegression {
    private PeerGridRegression() {}

    @FunctionalInterface
    interface Sink {
        void accept(int k, int index, int df, double beta, double se, double p, String status)
                throws IOException;
    }

    // Relative residual norm tolerance for predictors, as in R's lm.fit.
    private static final double RANK_SQUARED = 1e-14;
    private static final double ROUND_OFF = 64 * Math.ulp(1.0);

    /** All matrices have samples in columns. Pairs are preselected, unique, zero-based
     * (gene, variant) row indices. Only the leading max(grid) factors are used. */
    static void scan(double[][] expression, double[][] dosages, double[][] covariates,
                     double[][] factors, int[] grid, int[][] pairs, Sink sink) throws IOException {
        if (expression == null || expression.length == 0 || expression[0] == null ||
                dosages == null || dosages.length == 0 || covariates == null || factors == null ||
                grid == null || grid.length == 0 || pairs == null || pairs.length == 0 || sink == null)
            throw new IOException("Supply expression, dosage, covariate and factor matrices, a grid and cis pairs.");
        int n = expression[0].length;
        int previous = -1;
        for (int k : grid) {
            if (k <= previous || k > factors.length)
                throw new IOException("Use increasing nonnegative factor counts within the supplied matrix.");
            if (n - 2 - covariates.length <= k)
                throw new IOException("Insufficient residual degrees of freedom at " + k + " factors.");
            previous = k;
        }
        for (int[] pair : pairs) {
            if (pair == null || pair.length != 2 || pair[0] < 0 || pair[0] >= expression.length ||
                    pair[1] < 0 || pair[1] >= dosages.length)
                throw new IOException("Check the gene and variant indices of each cis pair.");
        }
        // Validate the entire shared design before emitting any associations.
        double[][] q = basis(covariates, factors, previous, n);
        Row[] genes = rows(expression, n, false);
        Row[] variants = rows(dosages, n, true);
        int from = 0;
        for (int k : grid) {
            int to = covariates.length + k;
            for (Row y : genes) y.project(q, from, to, false);
            for (Row x : variants) x.project(q, from, to, true);
            for (int i = 0; i < pairs.length; i++)
                test(genes[pairs[i][0]], variants[pairs[i][1]], k, i, n - to - 2, sink);
            from = to;
        }
    }

    private static double[][] basis(double[][] covariates, double[][] factors, int count, int n)
            throws IOException {
        double[][] q = new double[covariates.length + count][];
        for (int j = 0; j < q.length; j++) {
            boolean fixed = j < covariates.length;
            int index = fixed ? j : j - covariates.length;
            double[] values = (fixed ? covariates : factors)[index];
            String label = (fixed ? "covariate " : "factor ") + (index + 1);
            checkWidth(values, n);
            double[] v = values.clone();
            if (!scale(v)) throw new IOException("Nonfinite value in " + label + ".");
            double original = dot(v, v);
            // Modified Gram-Schmidt with reorthogonalization preserves the prefix order.
            for (int pass = 0; pass < 2; pass++) {
                center(v);
                for (int i = 0; i < j; i++) subtract(v, q[i]);
            }
            double ss = dot(v, v);
            if (!(ss > RANK_SQUARED * original))
                throw new IOException("Rank-deficient design at " + label +
                        ". Remove constant or dependent predictors. An intercept is already included.");
            double norm = Math.sqrt(ss);
            for (int i = 0; i < v.length; i++) v[i] /= norm;
            q[j] = v;
        }
        return q;
    }

    private static void checkWidth(double[] values, int n) throws IOException {
        if (values == null || values.length != n)
            throw new IOException("Use exactly the same samples in each matrix row.");
    }

    // Power-of-two scaling keeps cross-products in range without rounding normal values.
    private static int exponent(double[] v) {
        double largest = 0;
        for (double value : v) largest = Math.max(largest, Math.abs(value));
        return Math.getExponent(largest);
    }

    private static boolean scale(double[] v) {
        return scale(v, exponent(v));
    }

    private static boolean scale(double[] v, int exponent) {
        if (exponent > Double.MAX_EXPONENT) return false;
        for (int i = 0; i < v.length; i++) v[i] = Math.scalb(v[i], -exponent);
        return true;
    }

    private static void center(double[] v) {
        // Shift first to retain small variation around a large baseline.
        double offset = v[0], sum = 0, correction = 0;
        for (int i = 0; i < v.length; i++) {
            v[i] -= offset;
            double adjusted = v[i] - correction;
            double next = sum + adjusted;
            correction = (next - sum) - adjusted;
            sum = next;
        }
        double mean = sum / v.length;
        for (int i = 0; i < v.length; i++) v[i] -= mean;
    }

    private static double dot(double[] x, double[] y) {
        return dot(x,y,0,x.length);
    }

    // Pairwise reduction bounds roundoff in long sample vectors and keeps the inner loop simple.
    private static double dot(double[] x, double[] y, int lo, int hi) {
        if (hi-lo > 64) {
            int mid = (lo+hi) >>> 1;
            return dot(x,y,lo,mid) + dot(x,y,mid,hi);
        }
        double sum = 0;
        for (int i = lo; i < hi; i++) sum += x[i] * y[i];
        return sum;
    }

    private static void subtract(double[] v, double[] q) {
        double weight = dot(v, q);
        for (int i = 0; i < v.length; i++) v[i] -= weight * q[i];
    }

    private static Row[] rows(double[][] matrix, int n, boolean predictor) throws IOException {
        Row[] rows = new Row[matrix.length];
        for (int i = 0; i < matrix.length; i++) {
            checkWidth(matrix[i], n);
            rows[i] = new Row(matrix[i], predictor);
        }
        return rows;
    }

    private static final class Row {
        final double[] v;
        final int exponent;
        double original, ss;
        String issue;

        Row(double[] source, boolean predictor) {
            v = source.clone();
            exponent = exponent(v);
            if (!scale(v, exponent)) {
                issue = predictor ? "NONFINITE_DOSAGE" : "NONFINITE_EXPRESSION";
                return;
            }
            original = dot(v, v);
            center(v);
            ss = dot(v, v);
            if (!predictor) original = ss;
            if (ss == 0) issue = predictor ? "CONSTANT_DOSAGE" : "CONSTANT_EXPRESSION";
        }

        void project(double[][] q, int from, int to, boolean predictor) {
            if (issue != null) return;
            for (int j = from; j < to; j++) subtract(v, q[j]);
            if (to != from) ss = dot(v, v);
            if (ss <= original * (predictor ? RANK_SQUARED : ROUND_OFF * ROUND_OFF))
                issue = predictor ? "ALIASED_DOSAGE" : "ALIASED_EXPRESSION";
        }
    }

    private static void test(Row y, Row x, int k, int index, int df, Sink sink) throws IOException {
        if (x.issue != null || y.issue != null) {
            sink.accept(k, index, df, Double.NaN, Double.NaN, Double.NaN,
                    x.issue != null ? x.issue : y.issue);
            return;
        }
        // Regress the residual response on the residual dosage (Frisch-Waugh-Lovell).
        double xy = dot(x.v, y.v);
        double b = xy / x.ss;
        double rss = Math.fma(-b, xy, y.ss);
        if (rss <= 1e-5 * y.ss) {
            // Avoid catastrophic cancellation when the dosage explains nearly all variation.
            rss = 0;
            for (int i = 0; i < y.v.length; i++) {
                double r = Math.fma(-b, x.v[i], y.v[i]);
                rss += r * r;
            }
        }
        int shift = y.exponent - x.exponent;
        double beta = Math.scalb(b, shift);
        double error = Math.sqrt(rss / (df * x.ss));
        double se = Math.scalb(error, shift);
        if (!Double.isFinite(beta) || (b != 0 && beta == 0) || !Double.isFinite(se)) {
            sink.accept(k, index, df, Double.NaN, Double.NaN, Double.NaN, "NUMERIC");
        } else if (rss <= ROUND_OFF * ROUND_OFF * y.ss) {
            sink.accept(k, index, df, beta, Double.NaN, Double.NaN, "EXACT_FIT");
        } else if (!(se > 0)) {
            sink.accept(k, index, df, Double.NaN, Double.NaN, Double.NaN, "NUMERIC");
        } else {
            double p = 2 * T.cumulative(Math.abs(b / error), df, false, false);
            if (!(p >= 0 && p <= 1))
                sink.accept(k, index, df, beta, se, Double.NaN, "NUMERIC");
            else
                sink.accept(k, index, df, beta, se, p, p == 0 ? "P_UNDERFLOW" : "OK");
        }
    }
}
