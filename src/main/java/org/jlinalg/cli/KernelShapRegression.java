/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.apache.commons.math3.linear.Array2DRowRealMatrix;
import org.apache.commons.math3.linear.CholeskyDecomposition;
import org.apache.commons.math3.linear.DecompositionSolver;
import org.apache.commons.math3.linear.NonPositiveDefiniteMatrixException;

/** Efficiency-constrained coalition regression, with the paired iterative 0.9.1 estimate of precision. */
final class KernelShapRegression {
    interface Game { double[] value(boolean[] mask); }
    interface Draws { boolean[][] next(int iteration); }
    record Settings(boolean exact, int degree, int m, double tol, int maxIterations) {}
    record Fit(double[][] phi, double[][] se, double[] baseline, double[] prediction,
               int iterations, boolean converged, long exactCoalitions) {}

    private final int p;
    private final Settings config;
    private final double[] sizeMass;

    KernelShapRegression(int p, Settings config) {
        this.p = p;
        this.config = config;
        this.sizeMass = new double[p];
        double total = 0;
        for (int k = 1; k < p; k++) {
            sizeMass[k] = 1 / ((double) k * (p - k));
            total += sizeMass[k];
        }
        for (int k = 1; k < p; k++) sizeMass[k] /= total;
    }

    Fit fit(Game game, Draws draws) {
        boolean[] mask = new boolean[p];
        double[] baseline = game.value(mask);
        Arrays.fill(mask, true);
        double[] prediction = game.value(mask);
        int outputs = prediction.length;
        double[] delta = new double[outputs];
        for (int k = 0; k < outputs; k++) delta[k] = prediction[k] - baseline[k];
        if (p == 1) return new Fit(new double[][]{delta}, null, baseline, prediction, 0, true, 0);

        Normal fixed = new Normal(p, outputs);
        boolean exact = config.exact || config.degree == p / 2;
        int degree = exact ? p / 2 : config.degree;
        double residualMass = 0;
        long fixedCount = 0;
        for (int k = 1; k < p; k++) {
            if (k <= degree || k >= p - degree) {
                long count = combinations(p, Math.min(k, p - k));
                double w = sizeMass[k] / count;
                fixedCount = Math.addExact(fixedCount, count);
                addSubsets(fixed, game, baseline, k, w);
            } else {
                residualMass += sizeMass[k];
            }
        }
        if (exact) return new Fit(fixed.solve(delta), null, baseline, prediction, 0, true, fixedCount);

        Normal sum = new Normal(p, outputs);
        double[][] mean = new double[p][outputs];
        double[][] ss = new double[p][outputs];
        for (int iter = 1; iter <= config.maxIterations; iter++) {
            Normal batch = new Normal(p, outputs);
            batch.add(fixed);
            boolean[][] z = draws.next(iter);
            for (boolean[] row : z) batch.observe(row, game.value(row), baseline, residualMass / config.m);
            sum.add(batch);
            double[][] est = batch.solve(delta);
            for (int j = 0; j < p; j++) for (int k = 0; k < outputs; k++) {
                double diff = est[j][k] - mean[j][k];
                mean[j][k] += diff / iter;
                ss[j][k] += diff * (est[j][k] - mean[j][k]);
            }
            if (iter == 1 && iter < config.maxIterations) continue;
            // The constrained solution is invariant to scaling A and b by 1/n_iter.
            double[][] beta = sum.solve(delta);
            double[][] se = new double[p][outputs];
            boolean converged = iter > 1;
            for (int k = 0; k < outputs; k++) {
                double min = Double.POSITIVE_INFINITY, max = Double.NEGATIVE_INFINITY;
                double maxSe = 0;
                for (int j = 0; j < p; j++) {
                    se[j][k] = iter == 1 ? Double.NaN : Math.sqrt(Math.max(0, ss[j][k])) / iter;
                    min = Math.min(min, beta[j][k]);
                    max = Math.max(max, beta[j][k]);
                    maxSe = Math.max(maxSe, se[j][k]);
                }
                if (!(maxSe <= config.tol * (max - min))) converged = false;
            }
            if (converged || iter == config.maxIterations)
                return new Fit(beta,se,baseline,prediction,iter,converged,fixedCount);
        }
        throw new IllegalStateException("No Kernel SHAP iteration was performed");
    }

    private static long combinations(int n, int k) {
        double c = 1;
        for (int i = 1; i <= k; i++) c *= (double) (n + 1 - i) / i;
        if (c >= (1L << 53)) throw new IllegalArgumentException(
                "Exact coalition count exceeds precisely representable integer range. Choose a lower hybrid degree");
        return Math.round(c);
    }

    private void addSubsets(Normal fixed, Game game, double[] baseline, int size, double w) {
        boolean complement = size > p / 2;
        int n = Math.min(size,p - size);
        int[] indices = new int[n];
        boolean[] mask = new boolean[p];
        for (int i = 0; i < n; i++) indices[i] = i;
        while (true) {
            Arrays.fill(mask,complement);
            for (int i : indices) mask[i] = !complement;
            fixed.observe(mask,game.value(mask),baseline,w);
            int tail = n - 1;
            while (tail >= 0 && indices[tail] == p - n + tail) tail--;
            if (tail < 0) return;
            indices[tail]++;
            for (int i = tail + 1; i < n; i++) indices[i] = indices[i-1] + 1;
        }
    }

    private static final class Normal {
        private final double[][] a;
        private final double[][] b;

        Normal(int p, int outputs) {
            a = new double[p][p];
            b = new double[p][outputs];
        }

        void observe(boolean[] mask, double[] response, double[] baseline, double weight) {
            for (int i = 0; i < mask.length; i++) if (mask[i]) {
                for (int j = 0; j < mask.length; j++) if (mask[j]) a[i][j] += weight;
                for (int j = 0; j < response.length; j++) b[i][j] += weight * (response[j] - baseline[j]);
            }
        }

        void add(Normal other) {
            for (int i = 0; i < a.length; i++) {
                for (int j = 0; j < a.length; j++) a[i][j] += other.a[i][j];
                for (int j = 0; j < b[i].length; j++) b[i][j] += other.b[i][j];
            }
        }

        double[][] solve(double[] delta) {
            int p = a.length, outputs = delta.length;
            double[][] rhs = new double[p][outputs + 1];
            for (int i = 0; i < p; i++) {
                System.arraycopy(b[i], 0, rhs[i], 0, outputs);
                rhs[i][outputs] = 1;
            }
            DecompositionSolver solver;
            try {
                double scale = 0;
                for (int i = 0; i < p; i++) scale = Math.max(scale, a[i][i]);
                solver = new CholeskyDecomposition(new Array2DRowRealMatrix(a, false),
                        1e-13, scale * 1e-14).getSolver();
            } catch (NonPositiveDefiniteMatrixException ex) {
                throw new IllegalArgumentException("Singular coalition design. Increase --m, use a hybrid degree above zero, or select exact enumeration");
            }
            double[][] x = solver.solve(new Array2DRowRealMatrix(rhs,false)).getData();
            double total = 0;
            for (double[] row : x) total += row[outputs];
            double[][] phi = new double[p][outputs];
            for (int k = 0; k < outputs; k++) {
                double correction = -delta[k];
                for (double[] row : x) correction += row[k];
                correction /= total;
                for (int j = 0; j < p; j++) {
                    phi[j][k] = x[j][k] - correction * x[j][outputs];
                    if (!Double.isFinite(phi[j][k]))
                        throw new IllegalArgumentException("Nonfinite Kernel SHAP estimate. Check predicted values and feature scaling");
                }
            }
            return phi;
        }
    }
}
