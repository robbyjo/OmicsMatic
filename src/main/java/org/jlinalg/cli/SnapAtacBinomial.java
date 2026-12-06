/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.EnumSet;
import org.jlinalg.regression.RSmallWeightedQr;

/** Unpenalized binomial/logit working fits with stats::glm's default convergence criterion. */
final class SnapAtacBinomial {
    private static final double EPS = Math.ulp(1.0);
    private SnapAtacBinomial() { }

    enum Warning {
        FRACTIONAL("non-integer successes in a binomial glm"),
        CONVERGENCE("glm.fit: algorithm did not converge"),
        BOUNDARY("glm.fit: fitted probabilities numerically 0 or 1 occurred");
        final String message;
        Warning(String message) { this.message = message; }
    }

    record Fit(double beta, double se, double z, double p, double logP, EnumSet<Warning> warnings) {}

    static Fit fit(double[] x, double[] y) throws IOException {
        return fit(x, y, true);
    }

    static Fit fit(double[] x, double[] y, boolean positiveOnly) throws IOException {
        int n = y.length;
        if (x.length != n || n < 2) throw new IOException("The slope is not estimable after omitting missing expression values.");
        EnumSet<Warning> warnings = EnumSet.noneOf(Warning.class);
        double[] mu = new double[n], eta = new double[n], z = new double[n], weights = new double[n];
        for (int i = 0; i < n; i++) {
            if (!Double.isFinite(x[i]) || !Double.isFinite(y[i]) || y[i] < 0 || y[i] > 1)
                throw new IOException("The binomial model requires finite expression and accessibility between zero and one.");
            if (Math.abs(y[i] - Math.rint(y[i])) > .001) warnings.add(Warning.FRACTIONAL);
            mu[i] = (y[i] + .5) / 2;
            eta[i] = Math.log(mu[i] / (1 - mu[i]));
        }
        double oldDeviance = deviance(y, mu);
        double beta = Double.NaN, variance = Double.NaN;
        double[] previous = null;
        boolean converged = false;
        for (int iteration = 0; iteration < 25; iteration++) {
            for (int i = 0; i < n; i++) {
                double exp = Math.exp(eta[i]);
                double derivative = Math.abs(eta[i]) > 30 ? EPS : exp / ((1 + exp) * (1 + exp));
                z[i] = eta[i] + (y[i] - mu[i]) / derivative;
                weights[i] = (derivative * derivative) / (mu[i] * (1 - mu[i]));
            }
            var working = RSmallWeightedQr.binomialWorkingLine(x, z, weights);
            if (working.rank() < 2) throw new IOException("The original glm slope is aliased. Check expression variation among the fitted cells.");
            double[] coefficient = working.coefficients();
            double dev = update(x, y, mu, eta, coefficient);
            // glm.fit halves a nonfinite step toward the last accepted working fit.
            for (int half = 0; !Double.isFinite(dev) && previous != null && half < 25; half++) {
                for (int j = 0; j < 2; j++) coefficient[j] = (coefficient[j] + previous[j]) / 2;
                dev = update(x, y, mu, eta, coefficient);
            }
            if (!Double.isFinite(dev)) throw new IOException("The original binomial iteration cannot find a finite deviance.");
            beta = coefficient[1];
            variance = working.covarianceDiagonal()[1];
            if (Math.abs(dev - oldDeviance) / (.1 + Math.abs(dev)) < 1e-8) {
                converged = true;
                break;
            }
            oldDeviance = dev;
            previous = coefficient;
        }
        if (!converged) warnings.add(Warning.CONVERGENCE);
        for (double p : mu) {
            if (p < 10 * EPS || p > 1 - 10 * EPS) {
                warnings.add(Warning.BOUNDARY);
                break;
            }
        }
        double se = Math.sqrt(variance), statistic = beta / se;
        double p = positiveOnly && statistic < 0 ? 1 : 2 * jdistlib.Normal.cumulative(Math.abs(statistic), 0, 1, false, false);
        return new Fit(beta, se, statistic, p, p == 1 ? 0 : -Math.log10(p), warnings);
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
