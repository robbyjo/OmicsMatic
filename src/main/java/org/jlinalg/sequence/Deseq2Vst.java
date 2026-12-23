/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Arrays;
import java.util.Comparator;
import java.util.function.DoubleUnaryOperator;

/** Fitted variance stabilizers from DESeq2 1.52.0 R/vst.R. Inputs are normalized counts. */
public final class Deseq2Vst {
    private Deseq2Vst() {}
    public static final int GRID = 999;
    private static final double LN2 = Math.log(2);

    /** Parametric dispersion trend asymptDisp + extraPois / mean. */
    public static DoubleUnaryOperator parametric(double asymptDisp, double extraPois) {
        positive(extraPois, "extraPois");
        return closedForm(asymptDisp, 1 + extraPois);
    }

    public static DoubleUnaryOperator mean(double alpha) {
        return closedForm(alpha, 1);
    }

    private static DoubleUnaryOperator closedForm(double a, double b) {
        positive(a, "dispersion");
        // Factoring the parametric numerator gives b * exp(2 * asinh(sqrt(a*q/b))).
        double logRatio = Math.log(a) - Math.log(b);
        return q -> {
            validCount(q);
            double x = a * q / b;
            if (Double.isInfinite(x)) return Math.log(q) / LN2;
            return (2 * asinh(Math.sqrt(x)) - logRatio) / LN2 - 2;
        };
    }

    /** Coordinates at which to evaluate the fitted local dispersion function. */
    public static double[] grid(double maximum) {
        positive(maximum, "maximum normalized count");
        double[] x = new double[GRID];
        double step = asinh(maximum) / GRID;
        for (int i = 0; i < GRID; i++) x[i] = Math.sinh((i + 1) * step);
        return x;
    }

    /**
     * Local VST from a dispersion function sampled on grid(maximum), for the same matrix.
     * meanInverseFactor = mean(1 / sizeFactors). Include every gene in rowMeans.
     */
    public static DoubleUnaryOperator local(double maximum, double meanInverseFactor,
                                            double[] rowMeans, double[] dispersion) {
        positive(meanInverseFactor, "mean inverse size factor");
        if (dispersion.length != GRID || rowMeans.length < 2)
            throw new IllegalArgumentException("Require 999 local dispersions and at least two gene means");
        double[] x = grid(maximum), knots = new double[GRID - 1], area = new double[GRID - 1];
        double previous = 0, sum = 0;
        for (int i = 0; i < x.length; i++) {
            positive(dispersion[i], "local dispersion");
            double integrand = 1 / Math.sqrt(dispersion[i] * x[i] * x[i] + meanInverseFactor * x[i]);
            positive(integrand, "local integrand");
            if (i > 0) {
                knots[i-1] = asinh((x[i] + x[i-1]) / 2);
                sum += (x[i] - x[i-1]) * (integrand + previous) / 2;
                area[i-1] = sum;
            }
            previous = integrand;
        }
        DoubleUnaryOperator spline = fmm(knots, area);
        double[] sorted = rowMeans.clone();
        for (double value : sorted) validCount(value);
        Arrays.sort(sorted);
        double h1 = quantile(sorted, .95), h2 = quantile(sorted, .999);
        if (!(h2 > h1 && h1 > 0))
            throw new IllegalArgumentException("Local VST needs distinct positive 95th and 99.9th percentiles of gene means");
        double low = spline.applyAsDouble(asinh(h1));
        double scale = (Math.log(h2) - Math.log(h1)) / LN2 / (spline.applyAsDouble(asinh(h2)) - low);
        positive(scale, "local calibration scale");
        double offset = Math.log(h1) / LN2 - scale * low;
        return q -> {
            validCount(q);
            double result = scale * spline.applyAsDouble(asinh(q)) + offset;
            if (!Double.isFinite(result)) throw new IllegalArgumentException("Nonfinite local VST result");
            return result;
        };
    }

    /** Zero-based original row indices for the fast vst fit. Every row is still transformed. */
    public static int[] subset(double[] rowMeans, int nsub) {
        if (nsub < 1) throw new IllegalArgumentException("nsub must be positive");
        Integer[] order = new Integer[rowMeans.length];
        int count = 0;
        for (int i = 0; i < rowMeans.length; i++) {
            validCount(rowMeans[i]);
            if (rowMeans[i] > 5) order[count++] = i;
        }
        if (count < nsub)
            throw new IllegalArgumentException("Fewer than nsub rows have normalized mean > 5. Omit --nsub for the full fit");
        Arrays.sort(order, 0, count, Comparator.comparingDouble(i -> rowMeans[i]));
        int[] rows = new int[nsub];
        double step = nsub == 1 ? 0 : (count - 1.0) / (nsub - 1);
        // R rounds the one-based sequence to even before indexing.
        for (int j = 0; j < nsub; j++) rows[j] = order[(int)Math.rint(1 + j * step) - 1];
        return rows;
    }

    private static double quantile(double[] sorted, double p) {
        double index = (sorted.length - 1) * p;
        int lo = (int)index;
        double f = index - lo;
        return sorted[lo] * (1 - f) + sorted[lo+1] * f;
    }

    private static double asinh(double x) {
        return x > 1e150 ? Math.log(x) + LN2 : Math.log1p(x + x * (x / (1 + Math.hypot(1, x))));
    }

    private static void validCount(double x) {
        if (!Double.isFinite(x) || x < 0) throw new IllegalArgumentException("Use finite nonnegative normalized counts");
    }

    private static void positive(double x, String name) {
        if (!Double.isFinite(x) || x <= 0) throw new IllegalArgumentException("Require finite positive " + name);
    }

    // R splinefun's FMM endpoint conditions use the third divided differences of the
    // first and last four points. Solve for second derivatives, including both endpoints.
    private static DoubleUnaryOperator fmm(double[] x, double[] y) {
        int n = x.length;
        double[] h = new double[n-1], slope = new double[n-1];
        for (int i = 0; i < h.length; i++) {
            h[i] = x[i+1] - x[i];
            positive(h[i], "spline interval");
            slope[i] = (y[i+1] - y[i]) / h[i];
        }
        double[] diag = new double[n], upper = new double[n], second = new double[n];
        diag[0] = -1;
        upper[0] = 1;
        second[0] = 6 * h[0] * third(x, slope, 0);
        for (int i = 1; i < n; i++) {
            boolean last = i == n-1;
            double lower = last ? -1 : h[i-1];
            double ratio = lower / diag[i-1];
            diag[i] = (last ? 1 : 2 * (h[i-1] + h[i])) - ratio * upper[i-1];
            upper[i] = last ? 0 : h[i];
            double rhs = last ? 6 * h[n-2] * third(x, slope, n-4) : 6 * (slope[i] - slope[i-1]);
            second[i] = rhs - ratio * second[i-1];
        }
        second[n-1] /= diag[n-1];
        for (int i = n-2; i >= 0; i--) second[i] = (second[i] - upper[i] * second[i+1]) / diag[i];
        return value -> {
            int pos = Arrays.binarySearch(x, value);
            if (pos >= 0) return y[pos];
            // The zero and maximum counts both require cubic extrapolation.
            int i = Math.max(0, Math.min(n-2, -pos - 2));
            double dx = value - x[i];
            double b = slope[i] - h[i] * (2 * second[i] + second[i+1]) / 6;
            return y[i] + dx * (b + dx * (second[i] / 2 + dx * (second[i+1] - second[i]) / (6 * h[i])));
        };
    }

    private static double third(double[] x, double[] slope, int i) {
        double left = (slope[i+1] - slope[i]) / (x[i+2] - x[i]);
        double right = (slope[i+2] - slope[i+1]) / (x[i+3] - x[i+1]);
        return (right - left) / (x[i+3] - x[i]);
    }
}
