/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.loess;

import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;

import org.netlib.lapack.Dgeqr2;
import org.netlib.lapack.Dgesvd;
import org.netlib.util.intW;

/**
 * One-predictor Gaussian quadratic LOESS with the default interpolated surface
 * and unit observation weights of R stats::loess. The geometry, neighborhood
 * and interpolation rules follow R's loessf.f (ehg124, ehg127 and ehg128).
 */
public final class LoessInterpolation {
    private LoessInterpolation() {}

    /** Fitted values in input order and number of vertices requiring a pseudoinverse. */
    public record Result(double[] fitted, int singularFits) {
        public Result { fitted = fitted.clone(); }
        @Override public double[] fitted() { return fitted.clone(); }
    }

    private record Cell(int first, int last, double left, double right) {}
    private record Vertex(double value, double slope, boolean singular) {}

    /** Fit at the observed predictors. At least three neighbors are required. */
    public static Result fit(double[] x, double[] y, double span) {
        if (x == null || y == null || x.length != y.length || !(span > 0) || !Double.isFinite(span))
            throw new IllegalArgumentException("Supply paired LOESS vectors and a finite positive span");
        int n = x.length;
        int neighbors = Math.min(n, (int) Math.floor(n * span + 1e-5));
        if (neighbors < 3)
            throw new IllegalArgumentException("Quadratic LOESS needs at least three neighbors. Check span and input size");
        Integer[] order = new Integer[n];
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(x[i]) || !Double.isFinite(y[i]))
                throw new IllegalArgumentException("LOESS predictors and responses must be finite");
            order[i] = i;
        }
        Arrays.sort(order, Comparator.comparingDouble(i -> x[i]));
        double[] sorted = new double[n];
        for (int i = 0; i < n; i++) sorted[i] = x[order[i]];
        double[] knots = knots(sorted, span);
        Vertex[] vertices = new Vertex[knots.length];
        int singular = 0;
        double[] design = new double[Math.multiplyExact(neighbors, 4)];
        for (int i = 0; i < knots.length; i++) {
            vertices[i] = local(sorted, order, y, span, neighbors, knots[i], design);
            if (vertices[i].singular) singular++;
        }
        double[] fitted = new double[n];
        int j = 0;
        for (int i = 0; i < n; i++) {
            while (sorted[i] > knots[j + 1]) j++;
            double width = knots[j + 1] - knots[j];
            double t = (sorted[i] - knots[j]) / width;
            Vertex left = vertices[j], right = vertices[j + 1];
            double a = (1 - t) * (1 - t), b = t * t;
            double value = a * (1 + 2 * t) * left.value + b * (3 - 2 * t) * right.value
                    + (t * a * left.slope + b * (t - 1) * right.slope) * width;
            if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite LOESS interpolation");
            fitted[order[i]] = value;
        }
        return new Result(fitted, singular);
    }

    private static double[] knots(double[] x, double span) {
        int n = x.length, limit = Math.max(n, 200);
        double min = x[0], max = x[n - 1];
        double pad = 0.005 * Math.max(max - min, 1e-10 * Math.max(Math.abs(min), Math.abs(max)) + 1e-30);
        if (!(min < max) || !Double.isFinite(min - pad) || !Double.isFinite(max + pad))
            throw new IllegalArgumentException("LOESS needs varying predictors with a finite range");
        int cutoff = (int) Math.floor(n * (span * 0.2));
        var pending = new ArrayDeque<Cell>();
        pending.add(new Cell(0, n - 1, min - pad, max + pad));
        var points = new ArrayList<Double>();
        points.add(min - pad);
        points.add(max + pad);
        int cells = 1;
        while (!pending.isEmpty() && cells + 2 <= limit && points.size() < limit) {
            Cell c = pending.remove();
            if (c.last - c.first + 1 <= cutoff) continue;
            int mid = (c.first + c.last) >>> 1;
            // Search adjacent gaps in order 0, +1, -1, +2, -2, ... . If the
            // search reaches an edge, the original median remains the candidate.
            for (int offset = 0; mid + offset >= c.first && mid + offset < c.last;
                    offset = offset > 0 ? -offset : 1 - offset) {
                if (x[mid + offset] != x[mid + offset + 1]) {
                    mid += offset;
                    break;
                }
            }
            double split = x[mid];
            if (split == c.left || split == c.right) continue;
            points.add(split);
            pending.add(new Cell(c.first, mid, c.left, split));
            pending.add(new Cell(mid + 1, c.last, split, c.right));
            cells += 2;
        }
        return points.stream().mapToDouble(Double::doubleValue).sorted().toArray();
    }

    private static Vertex local(double[] x, Integer[] order, double[] y, double span,
                                int m, double q, double[] design) {
        // The m nearest observations form a contiguous sorted window. Ties
        // at the bandwidth have zero weight when span <= 1.
        int lo = 0, hi = x.length - m;
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (q - x[mid] > x[mid + m] - q) lo = mid + 1;
            else hi = mid;
        }
        double radius = Math.max(Math.abs(x[lo] - q), Math.abs(x[lo + m - 1] - q));
        double rho = radius * radius * Math.max(1, span);
        if (!(rho > 0) || !Double.isFinite(rho))
            throw new IllegalArgumentException("Zero or nonfinite LOESS neighborhood radius at " + q
                    + ". Check tied predictors and the requested span");
        int distinct = 0;
        double previous = Double.NaN;
        for (int i = 0; i < m; i++) {
            double delta = x[lo + i] - q;
            double t = Math.sqrt(delta * delta / rho);
            double kernel = 1 - t * t * t;
            double w = Math.sqrt(kernel * kernel * kernel);
            if (w > 0 && x[lo + i] != previous) {
                previous = x[lo + i];
                distinct++;
            }
            design[i] = w;
            design[m + i] = w * delta;
            design[2 * m + i] = w * (delta * delta);
            design[3 * m + i] = w * y[order[lo + i]];
        }
        double[] norm = new double[3];
        for (int j = 0; j < 3; j++) {
            double ss = 0;
            for (int i = j * m; i < (j + 1) * m; i++) ss += design[i] * design[i];
            if (!Double.isFinite(ss)) throw new IllegalArgumentException("LOESS column norm overflow");
            norm[j] = ss > 0 ? Math.sqrt(ss) : 1;
            for (int i = j * m; i < (j + 1) * m; i++) design[i] /= norm[j];
        }

        // The first three entries of the last column after QR of [X | y]
        // equal the needed entries of Q' y. Only the 3 by 3 R needs an SVD.
        intW info = new intW(0);
        double[] work = new double[256];
        Dgeqr2.dgeqr2(m, 4, design, 0, m, new double[4], 0, work, 0, info);
        if (info.val != 0) throw new ArithmeticException("LOESS QR failed with status " + info.val);
        double[] r = new double[9], u = new double[9], vt = new double[9], s = new double[3];
        for (int j = 0; j < 3; j++)
            for (int i = 0; i <= j; i++) r[3 * j + i] = design[m * j + i];
        Dgesvd.dgesvd("A", "A", 3, 3, r, 0, 3, s, 0, u, 0, 3, vt, 0, 3, work, 0, work.length, info);
        if (info.val != 0) throw new ArithmeticException("LOESS SVD failed with status " + info.val);
        double tol = s[0] * (100 * Math.ulp(1.0));
        // A weighted quadratic with fewer than three distinct, positive-weight
        // predictors is structurally singular. On large tied inputs roundoff in
        // the QR can push a spurious mode just above the tolerance. R's LINPACK
        // may retain that mode, so report these fits for review.
        int rank = Math.min(3, distinct);
        while (rank > 0 && s[rank - 1] <= tol) rank--;
        double value = 0, derivative = 0;
        for (int j = 0; j < rank; j++) {
            double dot = 0;
            for (int i = 0; i < 3; i++) dot += u[3 * j + i] * design[3 * m + i];
            value += (vt[j] / norm[0]) * (dot / s[j]);
            derivative += (vt[3 + j] / norm[1]) * (dot / s[j]);
        }
        if (!Double.isFinite(value) || !Double.isFinite(derivative))
            throw new ArithmeticException("Nonfinite LOESS coefficient at " + q);
        return new Vertex(value, derivative, rank < 3);
    }
}
