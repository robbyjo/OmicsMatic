/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;

/** Penalized Bernoulli likelihood with optional intercept and warm starts. */
final class GlmnetBinomial {
    private GlmnetBinomial() {}

    static double probability(double eta) {
        double exp = Math.exp(-Math.abs(eta));
        return eta >= 0 ? 1 / (1 + exp) : exp / (1 + exp);
    }

    static GlmnetNative.Model[] path(double[][] x, double[] y, double[] lambdas, double alpha,
                                     boolean withIntercept) throws IOException {
        int n = y.length, p = x[0].length, ones = 0;
        for (double value : y) {
            if (value == 1) ones++;
            else if (value != 0) throw new IOException("Binomial response must be 0 or 1");
        }
        if (Math.min(ones, n - ones) < 2) throw new IOException("Binomial training requires at least two observations of each class");
        double intercept = withIntercept ? Math.log(ones / (double) (n - ones)) : 0;
        double[][] columns = new double[p][n];
        double[] norm = new double[p], curvature = new double[p];
        for (int j = 0; j < p; j++) {
            for (int i = 0; i < n; i++) {
                columns[j][i] = x[i][j];
                norm[j] += x[i][j] * x[i][j] / n;
            }
        }
        double[] beta = new double[p], eta = new double[n], residual = new double[n], score = new double[n];
        double[] weights = new double[n], direction = new double[n];
        Arrays.fill(eta, intercept);
        var path = new GlmnetNative.Model[lambdas.length];
        for (int l = 0; l < lambdas.length; l++) {
            double l1 = lambdas[l] * alpha, l2 = lambdas[l] * (1 - alpha);
            int sweeps = 0;
            while (true) {
                double weightSum = 0;
                for (int i = 0; i < n; i++) {
                    double pr = probability(eta[i]);
                    score[i] = y[i] - pr;
                    weights[i] = Math.max(1e-12, pr * (1-pr));
                    weightSum += weights[i];
                }
                if (lambdas[l] == 0 && separates(y, eta))
                    throw new IOException("Complete separation at lambda zero; the ordinary binomial likelihood has no finite maximum");
                if (optimal(columns, score, beta, norm, l1, l2, withIntercept)) break;
                System.arraycopy(score, 0, residual, 0, n);
                double[] oldBeta = beta.clone();
                double oldIntercept = intercept;
                double oldObjective = objective(y, eta, beta, l1, l2);
                for (int j = 0; j < p; j++) {
                    double h = 0;
                    for (int i = 0; i < n; i++) h += weights[i] * columns[j][i] * columns[j][i];
                    curvature[j] = h / n;
                }
                // Coordinate descent on the local IRLS quadratic, with an exact
                // objective check on the resulting step before accepting it.
                double largest;
                do {
                    if (++sweeps > 100000)
                        throw new IOException("Binomial fit did not converge at lambda " + lambdas[l]);
                    largest = 0;
                    for (int j = 0; j < p; j++) {
                        if (curvature[j] == 0) continue;
                        double z = curvature[j] * beta[j] + dot(columns[j], residual) / n;
                        double next = Math.copySign(Math.max(0, Math.abs(z) - l1), z) / (curvature[j] + l2);
                        double change = next - beta[j];
                        if (change == 0) continue;
                        beta[j] = next;
                        largest = Math.max(largest, curvature[j] * change * change);
                        for (int i = 0; i < n; i++) residual[i] -= weights[i] * change * columns[j][i];
                    }
                    if (withIntercept) {
                        double change = Arrays.stream(residual).sum() / weightSum;
                        intercept += change;
                        largest = Math.max(largest, weightSum / n * change * change);
                        for (int i = 0; i < n; i++) residual[i] -= weights[i] * change;
                    }
                } while (largest > 1e-17);
                Arrays.fill(direction, intercept - oldIntercept);
                for (int j = 0; j < p; j++) {
                    double delta = beta[j] - oldBeta[j];
                    if (delta != 0) for (int i = 0; i < n; i++) direction[i] += delta * columns[j][i];
                }
                double fraction = 1;
                double[] nextEta = new double[n];
                while (true) {
                    for (int i = 0; i < n; i++) nextEta[i] = eta[i] + fraction * direction[i];
                    if (objective(y, nextEta, beta, l1, l2) <= oldObjective + 1e-14 * (1 + oldObjective)) break;
                    fraction *= 0.5;
                    if (fraction < 1e-12) throw new IOException("Binomial line search failed at lambda " + lambdas[l]);
                    for (int j = 0; j < p; j++) beta[j] = 0.5 * (oldBeta[j] + beta[j]);
                    intercept = 0.5 * (oldIntercept + intercept);
                }
                eta = nextEta;
            }
            path[l] = new GlmnetNative.Model(intercept, beta.clone());
        }
        return path;
    }

    private static double objective(double[] y, double[] eta, double[] beta, double l1, double l2) {
        double value = 0;
        for (int i = 0; i < y.length; i++) {
            double z = y[i] == 1 ? -eta[i] : eta[i];
            value += Math.max(z, 0) + Math.log1p(Math.exp(-Math.abs(z)));
        }
        value /= y.length;
        for (double b : beta) value += l1 * Math.abs(b) + 0.5*l2*b*b;
        return value;
    }

    private static boolean separates(double[] y, double[] eta) {
        for (int i = 0; i < y.length; i++)
            if ((y[i] == 1 ? eta[i] : -eta[i]) <= 0) return false;
        return true;
    }

    private static boolean optimal(double[][] columns, double[] score, double[] beta, double[] norm,
                                   double l1, double l2, boolean intercept) {
        final double tol = 1e-8;
        if (intercept && Math.abs(Arrays.stream(score).sum() / score.length) > tol) return false;
        for (int j = 0; j < beta.length; j++) {
            double gradient = dot(columns[j], score) / score.length - l2 * beta[j];
            double violation = beta[j] == 0 ? Math.max(0, Math.abs(gradient) - l1)
                    : Math.abs(gradient - Math.copySign(l1, beta[j]));
            if (violation > tol * Math.sqrt(norm[j])) return false;
        }
        return true;
    }

    private static double dot(double[] x, double[] y) {
        double sum = 0;
        for (int i = 0; i < x.length; i++) sum += x[i] * y[i];
        return sum;
    }
}
