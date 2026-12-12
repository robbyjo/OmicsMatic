/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.Arrays;
import jdistlib.Beta;
import jdistlib.T;
import org.jlinalg.omics.CellexStatistics;

/** Independent two-vector SciPy Pearson and Spearman correlations on double-precision data. */
public final class ScipyCorrelation {
    private ScipyCorrelation() {}

    public enum Method { PEARSON, SPEARMAN }
    public enum Missing { PROPAGATE, OMIT, RAISE }
    public enum Diagnostic { NONE, CONSTANT, NEAR_CONSTANT, NONFINITE, TOO_FEW, OMITTED }

    public record Result(int n, double statistic, double probability, Diagnostic diagnostic) {}

    /** Precomputes centering or average ranks once per column for many pairwise tests. */
    public static final class Column {
        private final Method method;
        private final double[] values;
        private final double[] centered;
        private final boolean constant, missing, positiveInfinity, negativeInfinity, nearConstant;
        private final double sd;

        public Column(double[] data, Method method) {
            if (data == null || method == null) throw new IllegalArgumentException("Specify a numerical column and a method");
            this.method = method;
            values = data.clone();
            boolean same = data.length > 0;
            boolean nan = false, pos = false, neg = false;
            for (double value : values) {
                same &= value == values[0];
                nan |= Double.isNaN(value);
                pos |= value == Double.POSITIVE_INFINITY;
                neg |= value == Double.NEGATIVE_INFINITY;
            }
            constant = same;
            missing = nan;
            positiveInfinity = pos;
            negativeInfinity = neg;
            if (constant || data.length < 2 || nan || (method == Method.PEARSON && (pos || neg))) {
                centered = null;
                sd = Double.NaN;
                nearConstant = false;
                return;
            }
            centered = method == Method.SPEARMAN ? StatisticsSupport.ranks(values) : data.clone();
            double mean = CellexStatistics.numpySum(centered, false) / centered.length;
            double scale = 0;
            for (int i = 0; i < centered.length; i++) {
                centered[i] -= mean;
                scale = Math.max(scale, Math.abs(centered[i]));
            }
            if (method == Method.SPEARMAN) {
                sd = Math.sqrt(dot(centered, centered) * (1.0 / (centered.length - 1)));
                nearConstant = false;
            } else {
                double ss = 0;
                for (double value : centered) {
                    double scaled = value / scale;
                    ss = Math.fma(scaled, scaled, ss);
                }
                sd = scale * Math.sqrt(ss);
                nearConstant = sd < 1e-13 * Math.abs(mean);
                for (int i = 0; i < centered.length; i++) centered[i] /= sd;
            }
        }
    }

    public static Result test(Column x, Column y, Alternative alternative, Missing missing, String version) {
        if (x.method != y.method || x.values.length != y.values.length) {
            throw new IllegalArgumentException("Match the method and sample count of both columns");
        }
        if (!("1.8.0".equals(version) || "1.10.0".equals(version) || "1.10.1".equals(version))) {
            throw new IllegalArgumentException("Choose a supported SciPy reference version");
        }
        int n = x.values.length;
        if (x.method == Method.PEARSON) {
            if (missing != Missing.PROPAGATE) throw new IllegalArgumentException("The original pearsonr has no nan_policy");
            if (version.equals("1.8.0") && alternative != Alternative.TWO_SIDED) {
                throw new IllegalArgumentException("SciPy 1.8.0 pearsonr supports a two-sided test");
            }
            if (n < 2) throw new IllegalArgumentException("Pearson correlation requires at least two observations");
        } else if (n <= 1) {
            return undefined(n, Diagnostic.TOO_FEW);
        }
        if (x.constant || y.constant) return undefined(n, Diagnostic.CONSTANT);
        if (x.method == Method.PEARSON) return pearson(x, y, n, alternative, version);

        // These releases detect NaN by summation. Opposing infinities can also take that branch.
        boolean invalidSum = x.missing || y.missing || ((x.positiveInfinity || y.positiveInfinity)
                && (x.negativeInfinity || y.negativeInfinity));
        if (invalidSum) {
            return switch (missing) {
                case PROPAGATE -> undefined(n, Diagnostic.NONFINITE);
                case RAISE -> throw new IllegalArgumentException("NaN detected in the selected Spearman pair");
                case OMIT -> omit(x.values, y.values, alternative);
            };
        }
        return spearman(x, y, n, alternative, Diagnostic.NONE);
    }

    private static Result pearson(Column x, Column y, int n, Alternative alternative, String version) {
        if (n == 2) {
            double r = Math.signum(x.values[1] - x.values[0]) * Math.signum(y.values[1] - y.values[0]);
            return new Result(n, r, 1, Double.isNaN(r) ? Diagnostic.NONFINITE : Diagnostic.NONE);
        }
        if (x.centered == null || y.centered == null || !Double.isFinite(x.sd) || !Double.isFinite(y.sd)) {
            throw new IllegalArgumentException("Pearson norm requires finite centered values. Inspect nonfinite values or rescale the input");
        }
        double r = clip(dot(x.centered, y.centered));
        double shape = n / 2.0 - 1;
        double prob;
        if (version.equals("1.10.1")) {
            prob = switch (alternative) {
                case TWO_SIDED -> 2 * betaTail((1 + Math.abs(r)) / 2, shape, false);
                case LESS -> betaTail((1 + r) / 2, shape, true);
                case GREATER -> betaTail((1 + r) / 2, shape, false);
            };
        } else {
            // 1.10.0 also used abs(r) for its one-sided tests (SciPy issue 17795).
            double tail = Beta.cumulative((1 - Math.abs(r)) / 2, shape, shape, true, false);
            prob = switch (alternative) {
                case TWO_SIDED -> 2 * tail;
                case LESS -> 1 - tail;
                case GREATER -> tail;
            };
        }
        return new Result(n, r, Math.min(1, prob), x.nearConstant || y.nearConstant ? Diagnostic.NEAR_CONSTANT : Diagnostic.NONE);
    }

    private static double betaTail(double x, double shape, boolean lower) {
        // Boost's half-shape beta law uses its arcsine form for the requested tail.
        if (shape == 0.5) return (2 / Math.PI) * Math.asin(Math.sqrt(lower ? x : 1 - x));
        return Beta.cumulative(x, shape, shape, lower, false);
    }

    private static Result omit(double[] x, double[] y, Alternative alternative) {
        double[] a = new double[x.length], b = new double[y.length];
        int kept = 0;
        boolean nonzero = false;
        for (int i = 0; i < x.length; i++) {
            if (Double.isFinite(x[i]) && Double.isFinite(y[i])) {
                a[kept] = x[i];
                b[kept++] = y[i];
                nonzero |= x[i] != 0 || y[i] != 0;
            }
        }
        if (!nonzero) return undefined(kept, Diagnostic.OMITTED);
        if (kept < 2) throw new IllegalArgumentException("Too few paired finite values for the original masked Spearman test");
        var left = new Column(Arrays.copyOf(a, kept), Method.SPEARMAN);
        var right = new Column(Arrays.copyOf(b, kept), Method.SPEARMAN);
        // The masked-array routine exposes zero as the underlying data of a masked correlation.
        if (left.constant || right.constant) return new Result(kept, 0, spearmanP(0, kept, alternative), Diagnostic.OMITTED);
        return spearman(left, right, kept, alternative, Diagnostic.OMITTED);
    }

    private static Result spearman(Column x, Column y, int n, Alternative alternative, Diagnostic diagnostic) {
        // The scalar returned by corrcoef for two columns is [1,0].
        double r = clip(dot(x.centered, y.centered) * (1.0 / (n - 1)) / y.sd / x.sd);
        return new Result(n, r, spearmanP(r, n, alternative), n == 2 && diagnostic == Diagnostic.NONE ? Diagnostic.TOO_FEW : diagnostic);
    }

    private static double spearmanP(double r, int n, Alternative alternative) {
        int df = n - 2;
        if (df == 0) return Double.NaN;
        double t = r * Math.sqrt(df / ((1 + r) * (1 - r)));
        return switch (alternative) {
            case LESS -> T.cumulative(t, df, true, false);
            case GREATER -> T.cumulative(t, df, false, false);
            case TWO_SIDED -> 2 * T.cumulative(Math.abs(t), df, false, false);
        };
    }

    private static double dot(double[] a, double[] b) {
        double result = 0;
        for (int i = 0; i < a.length; i++) result = Math.fma(a[i], b[i], result);
        return result;
    }

    private static double clip(double x) { return Math.max(-1, Math.min(1, x)); }
    private static Result undefined(int n, Diagnostic reason) {
        return new Result(n, Double.NaN, Double.NaN, reason);
    }
}
