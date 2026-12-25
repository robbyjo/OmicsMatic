/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.math3.linear.*;

/** Profile likelihood for a standardized common-factor model with bounded diagonal uniquenesses. */
final class FactorLikelihood {
    private FactorLikelihood() {}

    record Fit(double[] psi, RealMatrix pattern, double objective, int iterations, double score) {}
    private record State(double[] x, RealMatrix pattern, double value, double[] gradient) {}

    // For fixed Psi, projecting out the leading k eigenvectors leaves only the
    // residual roots in the likelihood. All eigensystems are symmetric, in descending order.
    private static State evaluate(double[][] r, int k, double[] x) {
        int p = r.length;
        double[][] scaled = new double[p][p];
        for (int i = 0; i < p; i++)
            for (int j = 0; j <= i; j++)
                scaled[i][j] = scaled[j][i] = r[i][j] / Math.sqrt(x[i] * x[j]);
        var eigen = new EigenDecomposition(new Array2DRowRealMatrix(scaled, false));
        double[] roots = eigen.getRealEigenvalues();
        double value = 0;
        for (int j = k; j < p; j++) {
            if (!(roots[j] > 0)) throw new IllegalArgumentException("Nonpositive scaled correlation eigenvalue");
            double v = roots[j] - 1;
            value += v - Math.log1p(v);
        }
        double[][] load = new double[p][k];
        double[] gradient = new double[p];
        for (int j = 0; j < k; j++) {
            var vector = eigen.getEigenvector(j);
            double weight = Math.max(0, roots[j] - 1);
            for (int i = 0; i < p; i++) {
                double l = vector.getEntry(i) * Math.sqrt(x[i] * weight);
                load[i][j] = l;
                gradient[i] += l * l;
            }
        }
        for (int i = 0; i < p; i++) gradient[i] = (gradient[i] + x[i] - 1) / (x[i] * x[i]);
        return new State(x, new Array2DRowRealMatrix(load, false), value, gradient);
    }

    static Fit fit(RealMatrix correlation, RealMatrix precision, int k, double lower) {
        return fit(correlation, precision, k, lower, 1 - 0.5 * k / correlation.getRowDimension());
    }

    static Fit fit(RealMatrix correlation, RealMatrix precision, int k, double lower, double startScale) {
        int p = correlation.getRowDimension();
        double[][] r = correlation.getData();
        double[] x = new double[p];
        for (int i = 0; i < p; i++)
            x[i] = Math.max(lower, Math.min(1, startScale / precision.getEntry(i, i)));
        var current = evaluate(r, k, x);
        double[][] inv = MatrixUtils.createRealIdentityMatrix(p).getData();
        for (int iteration = 0; iteration <= 500; iteration++) {
            // Only a gradient pointing out of the feasible interval can be ignored at a bound.
            double[] free = current.gradient.clone();
            double score = 0;
            for (int i = 0; i < p; i++) {
                if ((x[i] == lower && free[i] > 0) || (x[i] == 1 && free[i] < 0)) free[i] = 0;
                score = Math.max(score, Math.abs(free[i]));
            }
            if (score < 1e-7)
                return new Fit(x, current.pattern, current.value, iteration, score);
            double[] direction = multiply(inv, free);
            for (int i = 0; i < p; i++)
                direction[i] = free[i] == 0 && current.gradient[i] != 0 ? 0 : -direction[i];
            State next = step(r, k, lower, current, direction);
            if (next == null) {
                // Restart with a projected steepest descent step if curvature is unhelpful.
                inv = MatrixUtils.createRealIdentityMatrix(p).getData();
                for (int i = 0; i < p; i++) direction[i] = -free[i];
                next = step(r, k, lower, current, direction);
            }
            if (next == null || iteration == 500) {
                if (score < 1e-5) return new Fit(x, current.pattern, current.value, iteration, score);
                throw new IllegalArgumentException("Factor fit did not converge for " + k
                        + " factors. Check identifiability and the correlation matrix (projected score " + score + ")");
            }
            update(inv, current, next);
            current = next;
            x = next.x;
        }
        throw new IllegalStateException("Unreachable iteration");
    }

    private static State step(double[][] r, int k, double lower, State from, double[] direction) {
        for (double alpha = 1; alpha >= 1e-14; alpha *= 0.5) {
            double[] t = new double[direction.length];
            double slope = 0;
            for (int i = 0; i < t.length; i++) {
                t[i] = Math.max(lower, Math.min(1, from.x[i] + alpha * direction[i]));
                slope += from.gradient[i] * (t[i] - from.x[i]);
            }
            if (slope < 0) {
                State trial = evaluate(r, k, t);
                if (trial.value <= from.value + 1e-4 * slope && trial.value < from.value) return trial;
            }
        }
        return null;
    }

    private static double[] multiply(double[][] h, double[] v) {
        double[] y = new double[v.length];
        for (int i = 0; i < y.length; i++)
            for (int j = 0; j < y.length; j++) y[i] += h[i][j] * v[j];
        return y;
    }

    // Inverse BFGS update using the actual displacement after box projection.
    private static void update(double[][] h, State a, State b) {
        int p = h.length;
        double[] s = new double[p], y = new double[p];
        double sy = 0;
        for (int i = 0; i < p; i++) {
            s[i] = b.x[i] - a.x[i];
            y[i] = b.gradient[i] - a.gradient[i];
            sy += s[i] * y[i];
        }
        if (!(sy > 1e-16)) return;
        double[] hy = multiply(h, y);
        double yhy = 0;
        for (int i = 0; i < p; i++) yhy += y[i] * hy[i];
        double gamma = 1 + yhy / sy;
        for (int i = 0; i < p; i++)
            for (int j = 0; j <= i; j++)
                h[j][i] = h[i][j] += (gamma * s[i] * s[j] - s[i] * hy[j] - s[j] * hy[i]) / sy;
    }
}
