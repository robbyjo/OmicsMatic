/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;
import org.jlinalg.compute.BackendContext;
import org.jlinalg.compute.BackendPolicy;
import org.jlinalg.internal.LeastSquaresSolver;

/** Numerical binomial/logit GLM with stats::glm's default working response and stopping rule. */
final class MatchItPropensity {
    record Fit(double[] distance, double[] coefficients, int iterations) {}

    static Fit fit(double[][] x, int[] treatment, List<String> warnings) throws IOException {
        int n = x.length, p = x[0].length + 1;
        if (n <= p) throw new IOException("Supply more observations than fitted coefficients.");
        double[] mu = new double[n], eta = new double[n];
        for (int i = 0; i < n; i++) {
            mu[i] = (treatment[i] + 0.5) / 2;
            eta[i] = Math.log(mu[i] / (1 - mu[i]));
        }
        double oldDeviance = deviance(mu, treatment);
        double[] working = new double[n * p], response = new double[n];
        double[] beta = null;
        int iterations = 0;
        try (var context = BackendContext.select(BackendPolicy.CPU)) {
            for (int step = 1; step <= 25; step++) {
                for (int i = 0; i < n; i++) {
                    double exp = Math.exp(eta[i]);
                    double derivative = Math.abs(eta[i]) > 30 ? Math.ulp(1.0) : exp / ((1 + exp) * (1 + exp));
                    double root = Math.sqrt(derivative * derivative / (mu[i] * (1 - mu[i])));
                    response[i] = root * (eta[i] + (treatment[i] - mu[i]) / derivative);
                    working[i * p] = root;
                    for (int j = 1; j < p; j++) working[i * p + j] = root * x[i][j - 1];
                }
                beta = LeastSquaresSolver.solve(working, response, n, p, false, context.backend()).coefficients();
                for (int i = 0; i < n; i++) {
                    double value = beta[0];
                    for (int j = 1; j < p; j++) value += x[i][j-1] * beta[j];
                    eta[i] = value;
                    double exp = value < -30 ? Math.ulp(1.0) : value > 30 ? 1 / Math.ulp(1.0) : Math.exp(value);
                    mu[i] = exp / (1 + exp);
                }
                iterations = step;
                double dev = deviance(mu, treatment);
                if (!Double.isFinite(dev)) throw new IOException("Logistic deviance is nonfinite. Check separation and covariate scaling.");
                if (Math.abs(oldDeviance - dev) / (0.1 + Math.abs(dev)) < 1e-8) break;
                if (step == 25) throw new IOException("The logistic propensity model did not converge in 25 iterations. Check separation and model inputs.");
                oldDeviance = dev;
            }
        }
        for (double value : mu) {
            if (value < 10 * Math.ulp(1.0) || value > 1 - 10 * Math.ulp(1.0)) {
                warnings.add("The logistic model produced probabilities numerically near zero or one. Check separation and overlap.");
                break;
            }
        }
        return new Fit(mu, beta, iterations);
    }

    private static double deviance(double[] mu, int[] treatment) {
        double value = 0;
        for (int i = 0; i < mu.length; i++) value -= 2 * Math.log(treatment[i] == 1 ? mu[i] : 1 - mu[i]);
        return value;
    }
}
