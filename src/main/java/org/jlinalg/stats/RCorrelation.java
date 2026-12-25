/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.Arrays;
import java.util.Objects;
import java.util.concurrent.ConcurrentHashMap;
import jdistlib.Normal;
import jdistlib.T;

/** Two-vector correlation inference following R stats::cor.test with continuity disabled. */
public final class RCorrelation {
    private RCorrelation() {}

    public enum Inference { PEARSON_T, PERMUTATION, AS89, SPEARMAN_T, CONSTANT, NO_DF }

    /** Statistic is t for Pearson and S for Spearman. Undefined entries are NaN. */
    public record Result(int n, double estimate, double statistic, double p,
                         double lower, double upper, Inference inference, boolean ties) {}

    private static final double NA = Double.NaN;
    private static final ConcurrentHashMap<Integer,int[]> HISTOGRAMS = new ConcurrentHashMap<>();

    /** Discards incomplete pairs first. Confidence limits use Fisher's transformation for n > 3. */
    public static Result pearson(double[] x, double[] y, Alternative alternative, double confidence) {
        Objects.requireNonNull(alternative);
        if (!(confidence > 0 && confidence < 1))
            throw new IllegalArgumentException("Confidence must be strictly between zero and one");
        var pair = complete(x, y, 3);
        int n = pair[0].length;
        double r = productMoment(StatisticsSupport.centeredUnitScale(pair[0]),
                                 StatisticsSupport.centeredUnitScale(pair[1]));
        if (Double.isNaN(r)) return new Result(n, NA, NA, NA,
                n > 3 && alternative == Alternative.LESS ? -1 : NA,
                n > 3 && alternative == Alternative.GREATER ? 1 : NA, Inference.CONSTANT, false);
        double t = Math.sqrt(n - 2) * r / Math.sqrt(1 - r * r);
        double lo = NA, hi = NA;
        if (n > 3) {
            double z = (Math.log1p(r) - Math.log1p(-r)) / 2;
            double tail = (1 - confidence) / (alternative == Alternative.TWO_SIDED ? 2 : 1);
            double width = Normal.quantile(tail, 0, 1, false, false) / Math.sqrt(n - 3);
            lo = alternative == Alternative.LESS ? -1 : Math.tanh(z - width);
            hi = alternative == Alternative.GREATER ? 1 : Math.tanh(z + width);
        }
        return new Result(n, r, t, student(t, n - 2, alternative), lo, hi, Inference.PEARSON_T, false);
    }

    /**
     * With exact enabled (R's default), uses permutations for 2..9, AS 89 for 10..1290
     * and the t approximation otherwise. Ties force the t approximation.
     */
    public static Result spearman(double[] x, double[] y, Alternative alternative, boolean exact) {
        Objects.requireNonNull(alternative);
        var pair = complete(x, y, 2);
        int n = pair[0].length;
        double[] a = StatisticsSupport.ranks(pair[0]), b = StatisticsSupport.ranks(pair[1]);
        boolean ties = hasTies(a) || hasTies(b);
        for (int i = 0; i < n; i++) {
            a[i] -= (n + 1.0) / 2;
            b[i] -= (n + 1.0) / 2;
        }
        double r = productMoment(a, b);
        if (Double.isNaN(r)) return new Result(n, NA, NA, NA, NA, NA, Inference.CONSTANT, true);
        double scale = n * ((double)n * n - 1) / 6;
        double s = scale * (1 - r);
        double p;
        Inference inference;
        if (exact && !ties && n <= 1290) {
            inference = n <= 9 ? Inference.PERMUTATION : Inference.AS89;
            // Positive correlations are in the lower tail of S. Include the observed
            // value by moving its strict lower boundary to the next possible even S.
            boolean lower = alternative == Alternative.GREATER ||
                    (alternative == Alternative.TWO_SIDED && s <= scale);
            int bound = (int)Math.rint(s) + (lower ? 2 : 0);
            p = n <= 9 ? permutation(n, bound, lower) : edgeworth(n, bound, lower);
            if (alternative == Alternative.TWO_SIDED) p = Math.min(1, 2 * p);
        } else if (n == 2) {
            p = NA;
            inference = Inference.NO_DF;
        } else {
            inference = Inference.SPEARMAN_T;
            double rho = 1 - s / scale;
            double t = rho / Math.sqrt((1 - rho * rho) / (n - 2));
            p = student(t, n - 2, alternative);
        }
        return new Result(n, r, s, p, NA, NA, inference, ties);
    }

    private static double[][] complete(double[] x, double[] y, int minimum) {
        if (x == null || y == null || x.length != y.length)
            throw new IllegalArgumentException("Supply paired vectors of equal length");
        double[] a = new double[x.length], b = new double[x.length];
        int n = 0;
        for (int i = 0; i < x.length; i++) {
            if (Double.isInfinite(x[i]) || Double.isInfinite(y[i]))
                throw new IllegalArgumentException("Replace infinite values with finite data or NA");
            if (!Double.isNaN(x[i]) && !Double.isNaN(y[i])) {
                a[n] = x[i];
                b[n++] = y[i];
            }
        }
        if (n < minimum) throw new IllegalArgumentException("Need at least " + minimum + " complete pairs");
        if (n == a.length) return new double[][]{a, b};
        return new double[][]{Arrays.copyOf(a, n), Arrays.copyOf(b, n)};
    }

    private static boolean hasTies(double[] ranks) {
        boolean[] seen = new boolean[ranks.length + 1];
        for (double r : ranks) {
            if (seen[(int)r]) return true;
            seen[(int)r] = true;
        }
        return false;
    }

    private static double productMoment(double[] a, double[] b) {
        double xx = dot(a, a), yy = dot(b, b);
        if (xx == 0 || yy == 0) return NA;
        return Math.max(-1, Math.min(1, dot(a, b) / Math.sqrt(xx * yy)));
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0, correction = 0;
        for (int i = 0; i < a.length; i++) {
            double term = a[i] * b[i] - correction;
            double next = sum + term;
            correction = (next - sum) - term;
            sum = next;
        }
        return sum;
    }

    private static double student(double t, int df, Alternative alternative) {
        return switch (alternative) {
            case LESS -> T.cumulative(t, df, true, false);
            case GREATER -> T.cumulative(t, df, false, false);
            case TWO_SIDED -> 2 * T.cumulative(Math.abs(t), df, false, false);
        };
    }

    // Count once per n, including both observed endpoints. The largest table has 241 cells.
    private static double permutation(int n, int bound, boolean lower) {
        int[] counts = HISTOGRAMS.computeIfAbsent(n, size -> {
            int[] cells = new int[(size * size * size - size) / 3 + 1];
            enumerate(cells, (1 << size) - 1, 0, 0);
            return cells;
        });
        int tail = 0, total = 0;
        for (int i = 0; i < counts.length; i++) {
            total += counts[i];
            if ((i < bound) == lower) tail += counts[i];
        }
        return (double)tail / total;
    }

    private static void enumerate(int[] counts, int available, int i, int sum) {
        if (available == 0) counts[sum]++;
        for (int bits = available; bits != 0; bits &= bits - 1) {
            int delta = i - Integer.numberOfTrailingZeros(bits);
            enumerate(counts, available ^ Integer.lowestOneBit(bits), i + 1, sum + delta * delta);
        }
    }

    // Best & Roberts (1975), Algorithm AS 89, doi:10.2307/2347111.
    // Use R stats' inclusive-tail convention and normal approximation correction.
    private static double edgeworth(int n, int bound, boolean lower) {
        if (bound <= 0) return lower ? 0 : 1;
        if (bound > n * ((double)n * n - 1) / 3) return lower ? 1 : 0;
        double h = 1.0 / n;
        double z = (6.0 * (bound - 1) * h / (n * n - 1) - 1) * Math.sqrt(n - 1);
        double v = z * z;
        double a = .2274 + h * (.2531 + .1745 * h);
        double b = -.0758 + h * (.1033 + .3932 * h);
        double c = .0879 + .0151 * h;
        double d = .0072 - .0831 * h + v * h * (.0131 - .00046 * v);
        double correction = z * h * (a + v * (b - v * h * (c - v * d))) * Math.exp(-v / 2);
        double p = Normal.cumulative(z, 0, 1, lower, false) + (lower ? -correction : correction);
        return Math.max(0, Math.min(1, p));
    }
}
