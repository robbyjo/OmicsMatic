/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.mr;

import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Objects;
import org.apache.commons.math3.linear.MatrixUtils;
import org.apache.commons.math3.linear.SingularValueDecomposition;
import org.jlinalg.mrpresso.MrPressoRandom;
import org.jlinalg.regression.RSmallWeightedQr;

/**
 * Exposure measurement error sensitivity analysis for independent, harmonized instruments.
 * Polynomial extrapolation with heteroscedastic errors follows the weighted lm profile of
 * simex 1.8. Both exposure diagnostics follow Bowden et al. (doi:10.1093/ije/dyw220).
 */
public final class EggerSimex {
    private EggerSimex() {}

    public enum Policy { ALWAYS, P125 }
    public enum Diagnostic { GX, WEIGHTED }
    public enum Decision { SUPPRESS, NAIVE, SIMEX }
    public enum Fit { LINEAR, QUADRATIC }

    public record Settings(Policy policy, Diagnostic diagnostic, int simulations, int seed,
                           List<Double> lambdas, Fit fit, Fit varianceFit) {
        public Settings {
            Objects.requireNonNull(policy);
            Objects.requireNonNull(diagnostic);
            Objects.requireNonNull(fit);
            Objects.requireNonNull(varianceFit);
            if (seed == Integer.MIN_VALUE) throw new IllegalArgumentException("Invalid R integer seed");
            if (simulations < 2) throw new IllegalArgumentException("Use at least two simulations per lambda");
            lambdas = List.copyOf(lambdas);
            int required = fit == Fit.QUADRATIC || varianceFit == Fit.QUADRATIC ? 2 : 1;
            if (lambdas.size() < required || new HashSet<>(lambdas).size() != lambdas.size()
                    || lambdas.stream().anyMatch(v -> !(v > 0) || !Double.isFinite(v)))
                throw new IllegalArgumentException("Supply at least " + required
                        + " distinct positive finite lambda values without repeats");
        }
    }

    public record Heterogeneity(double q, double iSquared) {}

    /** Covariance may be indefinite after extrapolation. Preserve the signed entries. */
    public record Regression(double intercept, double slope, double interceptVariance,
                             double covariance, double slopeVariance) {
        public Regression {
            finite(intercept);
            finite(slope);
            finite(interceptVariance);
            finite(covariance);
            finite(slopeVariance);
        }
    }

    public record Point(double lambda, Regression regression) {}
    /** Suppressed analyses return diagnostics with an empty path and no selected regression. */
    public record Result(Heterogeneity gx, Heterogeneity weighted, Decision decision,
                         List<Point> path, Regression selected, int flipped, int weak,
                         boolean essentiallyPerfect) {
        public Result { path = List.copyOf(path); }
    }

    /** Inclusive endpoints are an explicit convention for the article's "between" wording. */
    public static Decision decide(Policy policy, double iSquared) {
        if (!(iSquared >= 0 && iSquared <= 1)) throw new IllegalArgumentException("Invalid I-squared");
        if (Objects.requireNonNull(policy) == Policy.ALWAYS) return Decision.SIMEX;
        if (iSquared < 0.6) return Decision.SUPPRESS;
        return iSquared > 0.8 ? Decision.NAIVE : Decision.SIMEX;
    }

    public static Result analyze(List<HarmonizedInstrument> instruments, Settings settings) {
        int n = instruments.size();
        if (n < 3) throw new IllegalArgumentException("MR-Egger requires at least three independent instruments");
        var ids = new HashSet<String>();
        double[] x = new double[n], sx = new double[n], y = new double[n], w = new double[n];
        double[] scaled = new double[n], error = new double[n];
        int flipped = 0, weak = 0;
        for (int i = 0; i < n; i++) {
            var v = instruments.get(i);
            if (v.variantId() == null || v.variantId().isBlank() || !ids.add(v.variantId()))
                throw new IllegalArgumentException("Use distinct, nonblank variant IDs");
            x[i] = Math.abs(finite(v.exposureEffect()));
            sx[i] = finite(v.exposureStandardError());
            double sy = finite(v.outcomeStandardError());
            if (!(sx[i] > 0 && sy > 0)) throw new IllegalArgumentException("Standard errors must be positive");
            y[i] = finite(v.outcomeEffect());
            if (v.exposureEffect() < 0) {
                y[i] = -y[i];
                flipped++;
            }
            if (x[i] / sx[i] < Math.sqrt(10)) weak++;
            w[i] = precision(sy);
            scaled[i] = finite(x[i] / sy);
            error[i] = finite(sx[i] / sy);
        }
        Heterogeneity gx = heterogeneity(x, sx);
        Heterogeneity weighted = heterogeneity(scaled, error);
        Decision decision = decide(settings.policy(),
                (settings.diagnostic() == Diagnostic.GX ? gx : weighted).iSquared());
        if (decision == Decision.SUPPRESS)
            return new Result(gx, weighted, decision, List.of(), null, flipped, weak, false);

        var naive = RSmallWeightedQr.fit(x, y, w, true);
        // Ordinary TwoSampleMR floors sigma at one. The SIMEX zero point uses unmodified lm.
        Regression zero = regression(x, w, naive, decision == Decision.NAIVE);
        List<Point> path = new ArrayList<>();
        path.add(new Point(0, zero));
        Regression selected = zero;
        if (decision == Decision.SIMEX) {
            var rng = new MrPressoRandom(settings.seed(), MrPressoRandom.Sampling.REJECTION);
            double[] perturbed = new double[n];
            for (double lambda : settings.lambdas()) {
                var accumulator = new Replications();
                double scale = Math.sqrt(lambda);
                for (int j = 0; j < settings.simulations(); j++) {
                    // Orient once, before simulation. A perturbed exposure may cross zero.
                    for (int i = 0; i < n; i++)
                        perturbed[i] = x[i] + scale * rng.standardNormal() * sx[i];
                    try {
                        accumulator.add(regression(perturbed, w, RSmallWeightedQr.fit(perturbed, y, w, true), false));
                    } catch (IllegalArgumentException e) {
                        throw new IllegalArgumentException("lambda " + lambda + ", simulation " + (j + 1)
                                + ". " + e.getMessage(), e);
                    }
                }
                path.add(new Point(lambda, accumulator.finish()));
            }
            selected = extrapolate(path, settings);
        }
        return new Result(gx, weighted, decision, path, selected, flipped, weak, naive.essentiallyPerfect());
    }

    private static Heterogeneity heterogeneity(double[] x, double[] se) {
        double total = 0, sum = 0;
        for (int i = 0; i < x.length; i++) {
            double w = precision(se[i]);
            total += w;
            sum += w * x[i];
        }
        double mean = finite(sum / finite(total));
        double q = 0;
        for (int i = 0; i < x.length; i++) {
            double d = x[i] - mean;
            q += precision(se[i]) * (d * d);
        }
        return new Heterogeneity(finite(q), q == 0 ? 0 : Math.max(0, (q - (x.length - 1)) / q));
    }

    private static Regression regression(double[] x, double[] w, RSmallWeightedQr.Fit f, boolean floor) {
        if (f.rank() != 2) throw new IllegalArgumentException("Rank-deficient Egger fit. Check variation after orientation");
        double sum = 0, weight = 0;
        for (int i = 0; i < w.length; i++) {
            sum += w[i] * x[i];
            weight += w[i];
        }
        double variance = floor ? Math.max(1, f.residualVariance()) : f.residualVariance();
        double vb = f.covarianceDiagonal()[1] * variance;
        return new Regression(f.coefficients()[0], f.coefficients()[1],
                f.covarianceDiagonal()[0] * variance, -(sum / finite(weight)) * vb, vb);
    }

    /** Mean within-fit covariance minus sample covariance of the simulated coefficients. */
    private static final class Replications {
        int count;
        double a, b, va, vb, cov, aa, bb, ab;

        void add(Regression fit) {
            double da = fit.intercept() - a, db = fit.slope() - b;
            count++;
            a += da / count;
            b += db / count;
            aa += da * (fit.intercept() - a);
            ab += da * (fit.slope() - b);
            bb += db * (fit.slope() - b);
            va += fit.interceptVariance();
            vb += fit.slopeVariance();
            cov += fit.covariance();
        }

        Regression finish() {
            return new Regression(a, b, va / count - aa / (count - 1),
                    cov / count - ab / (count - 1), vb / count - bb / (count - 1));
        }
    }

    private static Regression extrapolate(List<Point> path, Settings s) {
        double[] coef = predictionWeights(path, s.fit());
        double[] var = s.fit() == s.varianceFit() ? coef : predictionWeights(path, s.varianceFit());
        double a = 0, b = 0, va = 0, vb = 0, cov = 0;
        for (int i = 0; i < path.size(); i++) {
            var f = path.get(i).regression();
            a += coef[i] * f.intercept();
            b += coef[i] * f.slope();
            va += var[i] * f.interceptVariance();
            cov += var[i] * f.covariance();
            vb += var[i] * f.slopeVariance();
        }
        return new Regression(a, b, va, cov, vb);
    }

    /** Apply the polynomial predictor at lambda = -1 to every response with the same design. */
    private static double[] predictionWeights(List<Point> path, Fit fit) {
        int p = fit == Fit.LINEAR ? 2 : 3;
        double[][] design = new double[path.size()][p];
        for (int i = 0; i < path.size(); i++) {
            double t = path.get(i).lambda();
            design[i][0] = 1;
            design[i][1] = t;
            if (p == 3) design[i][2] = finite(t * t);
        }
        var svd = new SingularValueDecomposition(MatrixUtils.createRealMatrix(design));
        if (!(svd.getConditionNumber() < 1e7))
            throw new IllegalArgumentException("Unstable extrapolation. Use well separated, moderate lambda values");
        double[] eval = p == 2 ? new double[]{1,-1} : new double[]{1,-1,1};
        return svd.getSolver().getInverse().preMultiply(eval);
    }

    private static double precision(double se) {
        double p = finite(1 / (se * se));
        if (!(p > 0)) throw new IllegalArgumentException("Precision underflow. Review measurement units");
        return p;
    }

    private static double finite(double value) {
        if (!Double.isFinite(value)) throw new IllegalArgumentException("Nonfinite MR calculation. Review data and units");
        return value;
    }
}
