/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/** Logistic Fisher scoring with a fixed logit offset and optional Jeffreys penalty.
 * X is column-major. A constrained fit keeps the marker in the information determinant. */
final class RegenieFirth {
    private RegenieFirth() {}

    record Fit(double[] beta, double[] eta, double[] probability, double[] weight,
               double[][] lower, double likelihood) {
        double lastSe() { return 1 / lower[lower.length - 1][lower.length - 1]; }

        /** Solve the leading principal subsystem using the information Cholesky factor. */
        void solve(double[] rhs) {
            int n = rhs.length;
            for (int j = 0; j < n; j++) {
                for (int k = 0; k < j; k++) rhs[j] -= lower[j][k] * rhs[k];
                rhs[j] /= lower[j][j];
            }
            for (int j = n - 1; j >= 0; j--) {
                for (int k = j + 1; k < n; k++) rhs[j] -= lower[k][j] * rhs[k];
                rhs[j] /= lower[j][j];
            }
        }

        double[] direction(double[] y, double[][] x, int free, boolean penalized, Fit solver) {
            double[] step = new double[free], row = new double[x.length];
            for (int i = 0; i < y.length; i++) {
                double r = y[i] - probability[i];
                if (penalized) {
                    // h_i = w_i || L^{-1} x_i ||^2. Include the constrained column.
                    double square = 0;
                    for (int j = 0; j < x.length; j++) {
                        double q = x[j][i];
                        for (int k = 0; k < j; k++) q -= lower[j][k] * row[k];
                        row[j] = q / lower[j][j];
                        square += row[j] * row[j];
                    }
                    r += weight[i] * square * (0.5 - probability[i]);
                }
                for (int j = 0; j < free; j++) step[j] += x[j][i] * r;
            }
            solver.solve(step);
            return step;
        }
    }

    static Fit evaluate(double[] y, double[][] x, double[] offset, double[] beta, boolean penalized)
            throws IOException {
        return evaluate(y, x, offset, beta, penalized, null);
    }

    private static Fit evaluate(double[] y, double[][] x, double[] offset, double[] beta, boolean penalized,
                                double[][] fixedInfo) throws IOException {
        double[] eta = offset.clone(), p = new double[y.length], w = new double[y.length];
        double[][] l = new double[x.length][x.length];
        double logL = 0;
        for (int j = 0; j < x.length; j++)
            for (int i = 0; i < y.length; i++) eta[i] += x[j][i] * beta[j];
        for (int i = 0; i < y.length; i++) {
            double t = Math.exp(-Math.abs(eta[i]));
            p[i] = (eta[i] < 0 ? t : 1) / (1 + t);
            w[i] = t / ((1 + t) * (1 + t));
            logL -= Math.log1p(t) + Math.max(0, y[i] == 1 ? -eta[i] : eta[i]);
        }
        for (int j = 0; j < x.length; j++) {
            for (int k = 0; k <= j; k++) {
                double sum = 0;
                for (int i = 0; i < y.length; i++) sum += x[j][i] * w[i] * x[k][i];
                if (fixedInfo != null) sum += fixedInfo[j][k];
                double diagonalScale = sum;
                for (int h = 0; h < k; h++) sum -= l[j][h] * l[k][h];
                if (j == k) {
                    if (!(sum > Math.max(1e-20, diagonalScale * 1e-14)) || !Double.isFinite(sum))
                        throw new IOException("Singular binary information. Check separation, offsets and design");
                    l[j][j] = Math.sqrt(sum);
                    if (penalized) logL += Math.log(l[j][j]);
                } else l[j][k] = sum / l[k][k];
            }
        }
        if (!Double.isFinite(logL)) throw new IOException("Nonfinite binary log likelihood");
        return new Fit(beta, eta, p, w, l, logL);
    }

    static Fit fit(double[] y, double[][] x, double[] offset, double[] start, int free, boolean penalized)
            throws IOException {
        return fit(y, x, offset, start, free, penalized, 1e-9);
    }

    static Fit fit(double[] y, double[][] x, double[] offset, double[] start, int free,
                   boolean penalized, double tolerance) throws IOException {
        return fit(y, x, offset, start, free, penalized, tolerance, null);
    }

    static Fit penalized(double[] y, double[][] x, double[] offset, double[] start, int free, double[][] fixedInfo)
            throws IOException {
        return fit(y, x, offset, start, free, true, 1e-9, fixedInfo);
    }

    private static Fit fit(double[] y, double[][] x, double[] offset, double[] start, int free,
                           boolean penalized, double tolerance, double[][] fixedInfo) throws IOException {
        Fit at = evaluate(y, x, offset, Arrays.copyOf(start, x.length), penalized, fixedInfo);
        for (int iter = 0; iter < 250; iter++) {
            // The determinant and leverages use the augmented information. The
            // working logistic step still uses only rows with observed outcomes.
            Fit solver = fixedInfo == null ? at : evaluate(y, x, offset, at.beta, false);
            double[] step = at.direction(y, x, free, penalized, solver);
            double max = 0;
            for (int i = 0; i < y.length; i++) {
                double move = 0;
                for (int j = 0; j < free; j++) move += x[j][i] * step[j];
                max = Math.max(max, Math.abs(move));
            }
            if (max <= tolerance) return at;
            if (!Double.isFinite(max)) break;
            // At unit leverage (e.g. one carrier), the adjusted score for that
            // row has slope -2w while ordinary Fisher scoring uses w. Full steps
            // can then oscillate across the optimum. Damp persistent penalized
            // fits without relaxing either the step or likelihood checks.
            double scale = Math.min(penalized && iter >= 20 ? 0.5 : 1, 5 / max);
            Fit next = null;
            for (int search = 0; search < 30; search++, scale *= .5) {
                double[] proposal = at.beta.clone();
                for (int j = 0; j < free; j++) proposal[j] += scale * step[j];
                Fit trial = evaluate(y, x, offset, proposal, penalized, fixedInfo);
                double slack = 1e-12 * (1 + Math.abs(at.likelihood));
                if (trial.likelihood >= at.likelihood - slack) {
                    next = trial;
                    break;
                }
            }
            if (next == null) break;
            at = next;
        }
        throw new IOException("Logistic model did not converge. Check case counts, separation and LOCO scale");
    }
}
