/*
 * AS 155 as distributed in SEAK 0.4.3, specialized for central chi-square(1)
 * terms and sigma=0. Original notice follows.
 *
 * Copyright (c) Robert Davies
 * All rights reserved.
 *
 * Redistribution and use in source and binary forms, with or without
 * modification, are permitted provided that the following conditions are met:
 *
 * 1. Redistributions of source code must retain the above copyright notice, this
 *    list of conditions and the following disclaimer.
 * 2. Redistributions in binary form must reproduce the above copyright notice,
 *   this list of conditions and the following disclaimer in the documentation
 *    and/or other materials provided with the distribution.
 *
 * THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
 * ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
 * WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
 * DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
 * ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
 * (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
 * LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
 * ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
 * (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
 * SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
 */
package org.jlinalg.cli;

import java.util.Arrays;

/** Davies' distribution of a linear combination of central chi-square(1) variates. */
final class SeakNativeDavies {
    private static final double PI = 3.14159265358979;
    private static final int LIMIT = 1_000_000;
    private static final double ACCURACY = 1e-7;
    private final int iterationLimit;
    private final double requestedAccuracy;
    private final double[] weights;
    private final double[] ascendingMagnitude;
    private final double quantile;
    private final double mean;
    private final double minimum;
    private final double maximum;
    private final double standardDeviation;
    private double smoothingVariance;
    private double integral;
    private double absoluteIntegral;
    private int calls;

    private SeakNativeDavies(double quantile, double[] weights, int limit, double accuracy) {
        iterationLimit = limit;
        requestedAccuracy = accuracy;
        this.quantile = quantile;
        this.weights = weights;
        double sum = 0, variance = 0, low = 0, high = 0;
        for (double weight : weights) {
            sum += weight;
            variance += 2 * weight * weight;
            low = Math.min(low, weight);
            high = Math.max(high, weight);
        }
        mean = sum;
        minimum = low;
        maximum = high;
        standardDeviation = Math.sqrt(variance);
        // The convergence-factor calculation consumes the smallest absolute weights first.
        Double[] sorted = Arrays.stream(weights).boxed().toArray(Double[]::new);
        Arrays.sort(sorted, (a, b) -> Double.compare(Math.abs(a), Math.abs(b)));
        ascendingMagnitude = Arrays.stream(sorted).mapToDouble(Double::doubleValue).toArray();
    }

    static double survival(double statistic, double[] weights) {
        return new SeakNativeDavies(statistic, weights, LIMIT, ACCURACY).evaluate();
    }

    /** Central AS 155 with caller-specified software controls, including CompQuadForm::davies. */
    static double survival(double statistic, double[] weights, int limit, double accuracy) {
        if (!Double.isFinite(statistic) || limit < 1 || !(accuracy > 0 && accuracy < 1))
            throw new IllegalArgumentException("Invalid Davies quantile or controls");
        return new SeakNativeDavies(statistic, weights, limit, accuracy).evaluate();
    }

    private void visit() {
        if (++calls > iterationLimit) {
            throw new ArithmeticException("Davies AS 155 exceeded its search limit");
        }
    }

    private static double square(double x) {
        return x * x;
    }

    /** Compute log(1+x), or its cancellation-sensitive remainder log(1+x)-x. */
    private static double logOne(double x, boolean full) {
        if (!Double.isFinite(x) || Math.abs(x) > 0.1) {
            return full ? Math.log(1 + x) : Math.log(1 + x) - x;
        }
        double z = x / (2 + x);
        double term = 2 * z * z * z;
        double sum = (full ? 2 : -x) * z;
        double z2 = z * z;
        for (int denominator = 3; ; denominator += 2) {
            double next = sum + term / denominator;
            if (next == sum) {
                return sum;
            }
            sum = next;
            term *= z2;
        }
    }

    private record Bound(double probability, double cutoff) { }

    private Bound errorBound(double u) {
        visit();
        double cutoff = u * smoothingVariance;
        double exponent = u * cutoff;
        for (int i = weights.length - 1; i >= 0; i--) {
            double x = 2 * u * weights[i], y = 1 - x;
            cutoff += weights[i] / y;
            exponent += square(x) / y + logOne(-x, false);
        }
        return new Bound(Math.exp(-0.5 * exponent), cutoff);
    }

    private record Cutoff(double value, double endpoint) { }

    private Cutoff cutoff(double accuracy, double endpoint) {
        double lo = 0, hi = endpoint, c1 = mean;
        double extreme = 2 * (endpoint > 0 ? maximum : minimum);
        Bound b = errorBound(hi / (1 + hi * extreme));
        while (b.probability() > accuracy) {
            lo = hi;
            c1 = b.cutoff();
            hi *= 2;
            b = errorBound(hi / (1 + hi * extreme));
        }
        double c2 = b.cutoff();
        while ((c1 - mean) / (c2 - mean) < 0.9) {
            double mid = (lo + hi) / 2;
            b = errorBound(mid / (1 + mid * extreme));
            if (b.probability() > accuracy) {
                lo = mid;
                c1 = b.cutoff();
            } else {
                hi = mid;
                c2 = b.cutoff();
            }
        }
        return new Cutoff(c2, hi);
    }

    private double truncation(double u, double auxiliaryVariance) {
        visit();
        double varianceTerm = (smoothingVariance + auxiliaryVariance) * square(u);
        double small = 2 * varianceTerm, largeLog = 0, largeFull = 0;
        int count = 0;
        for (double weight : weights) {
            double x = square(2 * u * weight);
            if (x > 1) {
                largeLog += Math.log(x);
                largeFull += logOne(x, true);
                count++;
            } else {
                small += logOne(x, true);
            }
        }
        double p = small + largeFull;
        double x = Math.exp(-0.25 * (small + largeLog)) / PI, y = Math.exp(-0.25 * p) / PI;
        double bound = Math.min(count == 0 ? 1 : 2 * x / count, p > 1 ? 2.5 * y : 1);
        return Math.min(bound, 0.5 * varianceTerm <= y ? 1 : y / (0.5 * varianceTerm));
    }

    private double truncationPoint(double start, double accuracy) {
        double target = start;
        if (truncation(target / 4, 0) > accuracy) {
            while (truncation(target, 0) > accuracy) {
                target *= 4;
            }
        } else {
            target /= 4;
            while (truncation(target / 4, 0) <= accuracy) {
                target /= 4;
            }
        }
        for (double factor : new double[]{2, 1.4, 1.2, 1.1}) {
            if (truncation(target / factor, 0) <= accuracy) {
                target /= factor;
            }
        }
        return target;
    }

    private double convergenceFactor(double x) {
        visit();
        double distance = Math.abs(x), sign = x > 0 ? 1 : -1, sum = 0;
        for (int i = 0; i < ascendingMagnitude.length; i++) {
            double weight = ascendingMagnitude[i];
            if (weight * sign <= 0) {
                continue;
            }
            double magnitude = Math.abs(weight), next = distance - magnitude, ceiling = magnitude / 0.0866;
            if (next > ceiling) {
                distance = next;
            } else {
                distance = Math.min(distance, ceiling);
                sum = (distance - next) / magnitude + (weights.length - i - 1);
                break;
            }
        }
        return sum > 100 ? Double.NaN : Math.pow(2, sum / 4) / (PI * square(distance));
    }

    private void integrate(int terms, double interval, double auxiliaryVariance) {
        double step = interval / PI;
        for (int k = terms; k >= 0; k--) {
            double u = (k + 0.5) * interval;
            double phase = -2 * u * quantile, absolutePhase = Math.abs(phase);
            double logAmplitude = -0.5 * smoothingVariance * square(u);
            for (int i = weights.length - 1; i >= 0; i--) {
                double x = 2 * weights[i] * u;
                logAmplitude -= 0.25 * logOne(square(x), true);
                double angle = Math.atan(x);
                phase += angle;
                absolutePhase += Math.abs(angle);
            }
            double amplitude = step * Math.exp(logAmplitude) / u;
            if (auxiliaryVariance != 0) {
                amplitude *= 1 - Math.exp(-0.5 * auxiliaryVariance * square(u));
            }
            integral += Math.sin(0.5 * phase) * amplitude;
            absoluteIntegral += 0.5 * absolutePhase * amplitude;
        }
    }

    private double evaluate() {
        if (!Double.isFinite(standardDeviation) || !Double.isFinite(mean)) {
            throw new ArithmeticException("Overflow in Davies AS 155 eigenvalue moments");
        }
        if (standardDeviation == 0) {
            return quantile > 0 ? 0 : 1;
        }
        double accuracy = requestedAccuracy, limit = iterationLimit, upper = 4.5 / standardDeviation, lower = -upper;
        double trunc = truncationPoint(16 / standardDeviation, 0.5 * accuracy);
        if (quantile != 0 && Math.max(maximum, -minimum) > 0.07 * standardDeviation) {
            double smooth = 0.25 * accuracy / convergenceFactor(quantile);
            if (Double.isFinite(smooth) && truncation(trunc, smooth) < 0.2 * accuracy) {
                smoothingVariance += smooth;
                trunc = truncationPoint(trunc, 0.25 * accuracy);
            }
        }
        accuracy *= 0.5;
        while (true) {
            Cutoff up = cutoff(accuracy, upper);
            upper = up.endpoint();
            double above = up.value() - quantile;
            if (above < 0) {
                return 0;
            }
            Cutoff down = cutoff(accuracy, lower);
            lower = down.endpoint();
            double below = quantile - down.value();
            if (below < 0) {
                return 1;
            }
            double interval = 2 * PI / Math.max(above, below);
            double terms = trunc / interval, auxiliary = 3 / Math.sqrt(accuracy);
            if (terms > 1.5 * auxiliary) {
                requireBudget(auxiliary, limit);
                int n = (int) Math.floor(auxiliary + 0.5);
                double spacing = trunc / n, distance = 2 * PI / spacing;
                if (distance > Math.abs(quantile)) {
                    double smooth = 0.33 * accuracy /
                            (1.1 * (convergenceFactor(quantile - distance) + convergenceFactor(quantile + distance)));
                    if (Double.isFinite(smooth)) {
                        accuracy *= 0.67;
                        integrate(n, spacing, smooth);
                        limit -= auxiliary;
                        smoothingVariance += smooth;
                        trunc = truncationPoint(trunc, 0.25 * accuracy);
                        accuracy *= 0.75;
                        continue;
                    }
                }
            }
            requireBudget(terms, limit);
            integrate((int) Math.floor(terms + 0.5), interval, 0);
            if (absoluteIntegral + requestedAccuracy / 10 == absoluteIntegral) {
                throw new ArithmeticException("Davies AS 155 detected loss of precision");
            }
            return 1 - (0.5 - integral);
        }
    }

    private static void requireBudget(double terms, double budget) {
        if (!(terms >= 0 && terms <= budget)) {
            throw new ArithmeticException("Davies AS 155 exhausted its integration budget");
        }
    }
}
