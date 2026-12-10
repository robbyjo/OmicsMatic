/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.regression;

import java.io.IOException;

/** Unit-weight binomial glm.fit with an intercept, one predictor and the default R deviance criterion. */
public final class RBinomialLine {
    private static final double EPS = Math.ulp(1.0);
    private RBinomialLine() {}

    public record Fit(double intercept, double slope, double slopeSE, double[] fitted, double deviance,
                      int rank, int iterations, boolean converged, boolean probabilityBoundary,
                      boolean fractionalResponse) {}

    public static Fit fit(double[] x, double[] y, boolean allowAliasedSlope) throws IOException {
        int n = y.length;
        if (x.length != n || n == 0) throw new IOException("No complete rows for the binomial model.");
        boolean fractional = false;
        double[] mu = new double[n], eta = new double[n], z = new double[n], weights = new double[n];
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(x[i]) || !Double.isFinite(y[i]) || y[i] < 0 || y[i] > 1)
                throw new IOException("The binomial model requires a finite predictor and a response between zero and one.");
            if (Math.abs(y[i] - Math.rint(y[i])) > .001) fractional = true;
            mu[i] = (y[i] + .5) / 2;
            eta[i] = Math.log(mu[i] / (1 - mu[i]));
        }
        double oldDeviance = deviance(y, mu);
        int rank = 0;
        int iterations = 0;
        double intercept = Double.NaN, beta = Double.NaN, variance = Double.NaN;
        double dev = oldDeviance;
        double[] previous = null;
        boolean converged = false;
        for (int iteration = 0; iteration < 25; iteration++) {
            for (int i = 0; i < n; i++) {
                double exp = Math.exp(eta[i]);
                double derivative = Math.abs(eta[i]) > 30 ? EPS : exp / ((1 + exp) * (1 + exp));
                z[i] = eta[i] + (y[i] - mu[i]) / derivative;
                weights[i] = (derivative * derivative) / (mu[i] * (1 - mu[i]));
            }
            iterations = iteration + 1;
            var working = RSmallWeightedQr.binomialWorkingLine(x, z, weights);
            rank = working.rank();
            if (rank == 0) throw new IOException("No estimable coefficients in the binomial model.");
            if (rank < 2 && !allowAliasedSlope) throw new IOException("The original glm slope is aliased. Check expression variation among the fitted cells.");
            double[] coefficient = working.coefficients();
            if (rank == 1) coefficient = new double[]{coefficient[0], 0};
            dev = update(x, y, mu, eta, coefficient);
            // glm.fit halves a nonfinite step toward the last accepted working fit.
            for (int half = 0; !Double.isFinite(dev) && previous != null && half < 25; half++) {
                for (int j = 0; j < 2; j++) coefficient[j] = (coefficient[j] + previous[j]) / 2;
                dev = update(x, y, mu, eta, coefficient);
            }
            if (!Double.isFinite(dev)) throw new IOException("The original binomial iteration cannot find a finite deviance.");
            intercept = coefficient[0];
            beta = rank == 2 ? coefficient[1] : Double.NaN;
            variance = rank == 2 ? working.covarianceDiagonal()[1] : Double.NaN;
            if (Math.abs(dev - oldDeviance) / (.1 + Math.abs(dev)) < 1e-8) {
                converged = true;
                break;
            }
            oldDeviance = dev;
            previous = coefficient;
        }
        boolean boundary = false;
        for (double p : mu) {
            if (p < 10 * EPS || p > 1 - 10 * EPS) {
                boundary = true;
                break;
            }
        }
        return new Fit(intercept, beta, Math.sqrt(variance), mu, dev, rank, iterations,
                       converged, boundary, fractional);
    }

    private static double update(double[] x, double[] y, double[] mu, double[] eta, double[] coefficient) {
        for (int i = 0; i < x.length; i++) {
            double value = coefficient[0] + x[i] * coefficient[1];
            eta[i] = value;
            double exp = value < -30 ? EPS : value > 30 ? 1/EPS : Math.exp(value);
            mu[i] = exp / (1 + exp);
        }
        return deviance(y, mu);
    }

    private static double deviance(double[] y, double[] mu) {
        double sum = 0;
        for (int i = 0; i < y.length; i++) {
            double loss = y[i] == 0 ? 0 : y[i] * Math.log(y[i] / mu[i]);
            if (y[i] < 1) loss += (1 - y[i]) * Math.log((1 - y[i]) / (1 - mu[i]));
            sum += 2 * loss;
        }
        return sum;
    }
}
