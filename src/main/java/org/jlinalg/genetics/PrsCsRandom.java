/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import org.jlinalg.stats.NumpyRandomState;

/**
 * One scalar-seeded NumPy RandomState stream per PRS-CS chromosome.
 * Normal draws (including those made inside gamma) share the same polar cache.
 * Gamma follows NumPy's legacy-distributions.c, legacy_standard_gamma.
 * GIG follows Devroye (2014) with the choices in PRS-CS fbc9ec0, gigrnd.py.
 */
final class PrsCsRandom {
    private static final int MAX_ATTEMPTS = 100_000;
    private final NumpyRandomState random;

    PrsCsRandom(long seed) {
        random = new NumpyRandomState(seed);
    }

    double normal() {
        double x = random.normal();
        if (!Double.isFinite(x)) throw new ArithmeticException("Nonfinite PRS-CS normal draw");
        return x;
    }

    double gamma(double shape, double scale) {
        if (!(shape > 0 && scale > 0 && Double.isFinite(shape) && Double.isFinite(scale)))
            throw new IllegalArgumentException("Require finite positive gamma shape and scale");
        return positive(scale * unitGamma(shape), "gamma draw");
    }

    private double exponential() {
        return -Math.log(1.0 - random.uniform());
    }

    private double unitGamma(double shape) {
        if (shape == 1.0) return exponential();
        if (shape < 1.0) {
            for (int i = 0; i < MAX_ATTEMPTS; i++) {
                double u = random.uniform();
                double e = exponential();
                if (u <= 1.0 - shape) {
                    double x = Math.pow(u, 1.0 / shape);
                    if (x <= e) return x;
                } else {
                    double y = -Math.log((1.0 - u) / shape);
                    double x = Math.pow(1.0 - shape + shape * y, 1.0 / shape);
                    if (x <= e + y) return x;
                }
            }
        } else {
            double d = shape - 1.0 / 3.0;
            double c = 1.0 / Math.sqrt(9.0 * d);
            for (int i = 0; i < MAX_ATTEMPTS; i++) {
                double z = normal();
                double v = 1.0 + c * z;
                if (v <= 0) continue;
                v = v * v * v;
                double u = random.uniform();
                if (u < 1.0 - 0.0331 * (z*z) * (z*z)
                        || Math.log(u) < 0.5 * z * z + d * (1.0 - v + Math.log(v)))
                    return d * v;
            }
        }
        throw new ArithmeticException("PRS-CS gamma rejection limit exceeded");
    }

    private static double logKernel(double x, double alpha, double order) {
        return -alpha * (Math.cosh(x) - 1) - order * (Math.exp(x) - x - 1);
    }

    private static double slope(double x, double alpha, double order) {
        return -alpha * Math.sinh(x) - order * (Math.exp(x) - 1);
    }

    /** GIG density proportional to x^(lambda-1) exp(-(a*x+b/x)/2) on x > 0. */
    double gig(double lambda, double a, double b) {
        if (!(Double.isFinite(lambda) && a > 0 && b > 0 && Double.isFinite(a) && Double.isFinite(b)))
            throw new IllegalArgumentException("Require finite GIG order and finite positive a and b");
        double order = Math.abs(lambda);
        double omega = positive(Math.sqrt(a * b), "GIG omega");
        // The original subtraction can round alpha to zero for a tiny effect.
        double alpha = Math.sqrt(omega * omega + order * order) - order;
        if (!Double.isFinite(alpha) || alpha < 0 || (alpha == 0 && order == 0))
            throw new ArithmeticException("Invalid PRS-CS GIG kernel");

        double right = -logKernel(1, alpha, order);
        double t = right > 2 ? Math.sqrt(2.0 / (alpha + order))
                : right < 0.5 ? Math.log(4.0 / (alpha + 2 * order)) : 1;
        double left = -logKernel(-1, alpha, order);
        double s = 1;
        if (left > 2) s = Math.sqrt(4.0 / (alpha * Math.cosh(1) + order));
        else if (left < 0.5) {
            if (alpha == 0) s = 1.0 / order;
            else {
                s = Math.log(1.0 + 1.0 / alpha + Math.sqrt(1.0 / (alpha * alpha) + 2.0 / alpha));
                if (order != 0) s = Math.min(1.0 / order, s);
            }
        }

        double eta = -logKernel(t, alpha, order);
        double theta = -logKernel(-s, alpha, order);
        double zeta = positive(-slope(t, alpha, order), "GIG right slope");
        double xi = positive(slope(-s, alpha, order), "GIG left slope");
        double l = 1.0 / xi, r = 1.0 / zeta;
        double upper = t - r * eta, lower = s - l * theta;
        double width = positive(upper + lower, "GIG central width");
        double area = positive(l + width + r, "GIG envelope area");
        for (int i = 0; i < MAX_ATTEMPTS; i++) {
            double u = random.uniform(), v = random.uniform(), w = random.uniform();
            double x;
            if (u < width / area) x = -lower + width * v;
            else if (u < (width + r) / area) x = upper - r * Math.log(v);
            else x = -lower + l * Math.log(v);
            double envelope = x > upper ? Math.exp(-eta - zeta * (x - t))
                    : x < -lower ? Math.exp(-theta + xi * (x + s)) : 1;
            if (!Double.isFinite(x) || !Double.isFinite(envelope))
                throw new ArithmeticException("Nonfinite PRS-CS GIG proposal");
            if (w * envelope <= Math.exp(logKernel(x, alpha, order))) {
                double y = Math.exp(x) * (order / omega
                        + Math.sqrt(1.0 + order * order / (omega * omega)));
                if (lambda < 0) y = 1.0 / y;
                return positive(y / Math.sqrt(a / b), "GIG draw");
            }
        }
        throw new ArithmeticException("PRS-CS GIG rejection limit exceeded");
    }

    private static double positive(double value, String label) {
        if (!(value > 0 && Double.isFinite(value)))
            throw new ArithmeticException("Nonpositive or nonfinite PRS-CS " + label);
        return value;
    }
}
