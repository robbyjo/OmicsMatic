/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;
import jdistlib.accelerator.CpuComputeBackend;
import jdistlib.accelerator.PivotedQrFactor;
import org.jlinalg.loess.RLowess;

/**
 * Dense, independent-sample limma voom transformation with library sizes already
 * incorporating normalization factors. Fit the common trend once, then transform
 * one row at a time. Does not change the older differential screening method.
 */
public final class VoomTransformation {
    private static final double LOG_TWO = Math.log(2);
    private static final double MILLION = log2(1e6);
    private final CpuComputeBackend backend = new CpuComputeBackend();
    private final int n, p;
    private final double[] design, depth, logScale, x, y;
    private final ScaledQr unweighted;
    private final int[] trendOrder;
    private final double span;

    /** Arrays belong to this individual result and can be modified by the caller. */
    public record Row(double[] logCpm, double[] weights, double[] coefficients,
                      double[] residuals, double[] adjusted) {}

    public static double adaptiveSpan(int features) {
        if (features < 2) throw new IllegalArgumentException("voom requires at least two features");
        return Math.min(1, .3 + .7 * Math.pow(50.0 / features, 1.0 / 3));
    }

    /** Rows are features by samples. The design is samples by numeric predictors. */
    public VoomTransformation(double[][] counts, double[][] predictors, double[] librarySizes, double span) {
        n = librarySizes.length;
        if (counts.length < 2 || n < 2 || predictors.length != n)
            throw new IllegalArgumentException("Require at least two features and two matched samples");
        p = predictors[0].length;
        if (p < 1 || p > n || !(span > 0 && span <= 1))
            throw new IllegalArgumentException("Require 1..N design columns and span in (0,1]");
        this.span = span;
        depth = librarySizes.clone();
        logScale = new double[n];
        design = new double[Math.multiplyExact(n,p)];
        double meanLogLibrary = 0;
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(depth[i]) || depth[i] <= 0 || predictors[i].length != p)
                throw new IllegalArgumentException("Check library size and design width at sample " + (i + 1));
            meanLogLibrary += log2(depth[i] + 1) / n;
            logScale[i] = log2(depth[i] + 1) - MILLION;
            System.arraycopy(predictors[i], 0, design, i*p, p);
        }
        unweighted = factor(design);
        double[] location = new double[counts.length], rootSd = new double[counts.length];
        int[] indices = new int[counts.length];
        int used = 0;
        boolean hasVariation = false;
        for (int j = 0; j < counts.length; j++) {
            double[] expression = logCpm(counts[j]);
            if (n == p || Arrays.stream(counts[j]).noneMatch(v -> v > 0)) continue;
            double[] beta = unweighted.solveLeastSquares(expression);
            double norm = 0;
            for (int i = 0; i < n; i++)
                norm = Math.hypot(norm, expression[i] - fitted(beta, i));
            // A perfect fit can leave a residual of a few ulps after QR. It cannot identify precision.
            if (!hasVariation) {
                double scale = 1;
                for (double v : expression) scale = Math.max(scale, Math.abs(v));
                hasVariation = norm > 32 * Math.ulp(scale) * Math.sqrt(n) * p;
            }
            indices[used] = j;
            location[used] = Arrays.stream(expression).average().orElseThrow() + meanLogLibrary - MILLION;
            rootSd[used++] = Math.sqrt(norm / Math.sqrt(n - p));
        }
        trendOrder = new int[used];
        if (n == p) {
            x = y = new double[0];
            return;
        }
        if (used < 2) throw new IllegalArgumentException("voom trend needs two or more nonzero features");
        if (!hasVariation) throw new IllegalArgumentException(
                "No measurable residual variation for voom precision. Check replication and design");
        double[] sx = Arrays.copyOf(location, used);
        var range = Arrays.stream(sx).summaryStatistics();
        double delta = .01 * (range.getMax() - range.getMin());
        var trend = RLowess.fit(sx, Arrays.copyOf(rootSd,used), new RLowess.Options(span,3,delta));
        x = trend.x();
        y = trend.fitted();
        int[] order = trend.originalIndices();
        for (int i = 0; i < used; i++) trendOrder[i] = indices[order[i]];
        if (x[0] == x[used-1]) throw new IllegalArgumentException("Need two distinct mean log counts to interpolate voom weights");
        // approxfun(..., ties=list("ordered",mean)) gives each tie its common fitted mean.
        for (int i = 0, end; i < used; i = end) {
            end = i + 1;
            while (end < used && x[end] == x[i]) end++;
            if (end > i + 1) Arrays.fill(y, i, end, Arrays.stream(y, i, end).average().orElseThrow());
        }
    }

    public double span() { return span; }
    public int residualDf() { return n - p; }
    public int[] trendFeatures() { return trendOrder.clone(); }
    public double[] trendLocations() { return x.clone(); }
    public double[] trendFitted() { return y.clone(); }

    private static double log2(double v) { return Math.log(v) / LOG_TWO; }
    private static double finite(double value) {
        if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite voom value. Check numeric range and design");
        return value;
    }

    private double[] logCpm(double[] row) {
        if (row.length != n) throw new IllegalArgumentException("Count and library size dimensions differ");
        double[] expression = new double[n];
        for (int i = 0; i < n; i++) {
            if (row[i] < 0) throw new IllegalArgumentException("Negative count at sample " + (i + 1));
            expression[i] = finite(log2((row[i] + .5) / (depth[i] + 1) * 1e6));
        }
        return expression;
    }

    private record ScaledQr(PivotedQrFactor qr, double[] scales) {
        double[] solveLeastSquares(double[] response) {
            double[] beta = qr.solveLeastSquares(response);
            for (int j = 0; j < beta.length; j++) beta[j] = finite(beta[j] / scales[j]);
            return beta;
        }
    }

    private ScaledQr factor(double[] matrix) {
        double[] scales = new double[p];
        double[] scaled = matrix.clone();
        for (int j = 0; j < p; j++) {
            double norm = 0;
            for (int i = 0; i < n; i++) norm = Math.hypot(norm, finite(matrix[i*p+j]));
            if (!(norm > 0) || !Double.isFinite(norm)) throw new IllegalArgumentException("Zero or invalid design column");
            scales[j] = norm;
            for (int i = 0; i < n; i++) scaled[i*p+j] /= norm;
        }
        var qr = backend.dgeqp3(scaled,n,p);
        if (qr.rank(1e-7) != p) throw new IllegalArgumentException("Rank deficient voom design. Remove redundant covariates");
        return new ScaledQr(qr, scales);
    }

    private double fitted(double[] beta, int i) {
        double value = 0;
        for (int j = 0; j < p; j++) value += design[i*p+j] * beta[j];
        return finite(value);
    }

    private double weight(double logCount) {
        if (x.length == 0) return 1;
        int at = Arrays.binarySearch(x, logCount);
        double s;
        if (at >= 0) s = y[at];
        else {
            int hi = -1 - at;
            if (hi == 0) s = y[0];
            else if (hi == x.length) s = y[hi - 1];
            else s = y[hi-1] + (y[hi]-y[hi-1]) * ((logCount-x[hi-1]) / (x[hi]-x[hi-1]));
        }
        double w = 1 / Math.pow(s,4);
        if (!Double.isFinite(w) || w <= 0)
            throw new IllegalArgumentException("Undefined voom precision weight. Check variation and replication");
        return w;
    }

    /** Add back only the named design effects selected by the caller, including any intercept. */
    public Row transform(double[] counts, boolean[] keep) {
        if (keep.length != p) throw new IllegalArgumentException("Incorrect add-back mask length");
        double[] expression = logCpm(counts);
        double[] preliminary = unweighted.solveLeastSquares(expression);
        double[] weights = new double[n], response = new double[n], weighted = new double[design.length];
        for (int i = 0; i < n; i++) {
            weights[i] = weight(fitted(preliminary, i) + logScale[i]);
            double root = Math.sqrt(weights[i]);
            response[i] = finite(expression[i] * root);
            for (int j = 0; j < p; j++) weighted[i*p+j] = design[i*p+j] * root;
        }
        double[] beta = factor(weighted).solveLeastSquares(response);
        double[] residuals = new double[n], adjusted = new double[n];
        for (int i = 0; i < n; i++) {
            residuals[i] = finite(expression[i] - fitted(beta, i));
            double add = 0;
            for (int j = 0; j < p; j++) if (keep[j]) add += design[i*p+j] * beta[j];
            adjusted[i] = finite(residuals[i] + add);
        }
        return new Row(expression, weights, beta, residuals, adjusted);
    }
}
