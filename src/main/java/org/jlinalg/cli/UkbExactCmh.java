/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.List;
import java.util.function.DoubleUnaryOperator;

import org.jlinalg.cli.UkbCollapseMeta.Binary;

/** Conditional distribution of the total number of case carriers given each table's margins. */
final class UkbExactCmh {
    private static final double EPS = Math.ulp(1.0);
    private static final double R_TOL = Math.sqrt(Math.sqrt(EPS));
    private static final double NEG_INF = Double.NEGATIVE_INFINITY;

    record Fit(double odds, double lower, double upper) {}
    record Test(double p, double log10P, Fit publishedScale, Fit refined, boolean refinedOnly) {}

    private final double[] logMass;
    private final int observed;

    private UkbExactCmh(double[] mass, int index) {
        logMass = mass;
        observed = index;
    }

    static Test test(List<Binary> eligible) {
        // The caller has validated totals and eligibility. Each support is shifted to start at zero.
        double[] joint = {0}, ordinary = {1};
        int index = 0;
        long cost = 0;
        for (Binary b : eligible) {
            long cases = b.caseCarriers() + b.caseNoncarriers();
            long controls = b.controlCarriers() + b.controlNoncarriers();
            long carriers = b.caseCarriers() + b.controlCarriers();
            long lo = Math.max(0, carriers - controls);
            long size = Math.min(cases, carriers) - lo + 1;
            if (size == 1) continue;
            cost += size * joint.length;
            if (cost > 25_000_000 || joint.length + size - 1 > 100_000)
                throw new IllegalArgumentException("Exact CMH support exceeds 100000 states or 25000000 "
                        + "convolution terms. Check counts or use a large-support conditional test");
            index += (int) (b.caseCarriers() - lo);
            double[] stratum = new double[(int) size];
            for (int i = 1; i < size; i++) {
                long x = lo + i;
                // Consecutive ratios of C(cases,x) C(controls,carriers-x).
                stratum[i] = stratum[i - 1] + Math.log(((double) (cases - x + 1) * (carriers - x + 1))
                        / ((double) x * (controls - carriers + x)));
            }
            // For compatibility, use ordinary-scale probabilities before exponential
            // tilting, including rounding in the tiny tails of each convolution.
            double norm = NEG_INF;
            for (double x : stratum) norm = addLogs(norm, x);
            double[] prob = new double[stratum.length];
            for (int i = 0; i < prob.length; i++) prob[i] = Math.exp(stratum[i] - norm);
            double[] ordinaryNext = new double[ordinary.length + prob.length - 1];
            for (int i = 0; i < ordinary.length; i++) {
                if (ordinary[i] == 0) continue;
                for (int j = 0; j < prob.length; j++) ordinaryNext[i + j] += ordinary[i] * prob[j];
            }
            ordinary = ordinaryNext;
            if (joint.length == 1) joint = stratum;
            else {
                double[] next = new double[joint.length + stratum.length - 1];
                Arrays.fill(next, NEG_INF);
                for (int i = 0; i < joint.length; i++)
                    for (int j = 0; j < stratum.length; j++)
                        next[i + j] = addLogs(next[i + j], joint[i] + stratum[j]);
                joint = next;
            }
        }
        if (joint.length == 1) throw new IllegalArgumentException("All carrier margins are constant");
        var distribution = new UkbExactCmh(joint, index);
        double tail = NEG_INF, total = NEG_INF;
        double limit = joint[index] + Math.log1p(1e-7);
        for (double log : joint) {
            total = addLogs(total, log);
            if (log <= limit) tail = addLogs(tail, log);
        }
        double logP = Math.min(0, tail - total);
        // R constructs the null probabilities in ordinary precision before tilting them.
        // Reproduce that numerical support for the compatibility fit only. Use the
        // full distribution for the p-value, the refined fit and underflowing endpoints.
        for (int i = 0; i < joint.length; i++) ordinary[i] = Math.log(ordinary[i]);
        var reference = new UkbExactCmh(ordinary, index);
        Fit refined = distribution.fit(true);
        boolean refinedOnly = !Double.isFinite(ordinary[index])
                || (index > 0 && !Double.isFinite(ordinary[index - 1]))
                || (index < joint.length - 1 && !Double.isFinite(ordinary[index + 1]));
        Fit source = refinedOnly ? refined : reference.fit(false);
        return new Test(Math.exp(logP), logP / Math.log(10), source, refined, refinedOnly);
    }

    private static double addLogs(double a, double b) {
        return Math.max(a, b) + Math.log1p(Math.exp(-Math.abs(a - b)));
    }

    private enum Target { MEAN, LOWER, UPPER }

    // Under a common odds ratio theta, probability at i is proportional to mass[i] * theta^i.
    // Each score increases in log(theta). Scale by the modal weight before summing.
    private double score(double logTheta, Target target) {
        int end = logMass.length - 1;
        if (logTheta == NEG_INF || logTheta == Double.POSITIVE_INFINITY) {
            int point = logTheta < 0 ? 0 : end;
            return switch (target) {
                case MEAN -> point - observed;
                case LOWER -> (point >= observed ? 1 : 0) - 0.025;
                case UPPER -> 0.025 - (point <= observed ? 1 : 0);
            };
        }
        double peak = NEG_INF;
        for (int i = 0; i <= end; i++) peak = Math.max(peak, logMass[i] + i * logTheta);
        double sum = 0, moment = 0;
        for (int i = 0; i <= end; i++) {
            double weight = Math.exp(logMass[i] + i * logTheta - peak);
            sum += weight;
            moment += switch (target) {
                case MEAN -> (i - observed) * weight;
                case LOWER -> i >= observed ? weight : 0;
                case UPPER -> i <= observed ? weight : 0;
            };
        }
        return switch (target) {
            case MEAN -> moment / sum;
            case LOWER -> moment / sum - 0.025;
            case UPPER -> 0.025 - moment / sum;
        };
    }

    private Fit fit(boolean refine) {
        return new Fit(solve(Target.MEAN, refine), solve(Target.LOWER, refine), solve(Target.UPPER, refine));
    }

    private double solve(Target target, boolean refine) {
        if (observed == 0 && target != Target.UPPER) return 0;
        if (observed == logMass.length - 1 && target != Target.LOWER) return Double.POSITIVE_INFINITY;
        double sign = score(0, target);
        if (sign == 0) return 1;
        if (refine) return Math.exp(root(x -> score(x, target), -128, 128, 1e-12));
        // R mantelhaen.test inverts on the reciprocal scale for odds > 1. Its default
        // absolute uniroot tolerance can visibly change high odds. Emit both fits.
        if (sign > 0) return root(x -> score(Math.log(x), target), 0, 1, R_TOL);
        if (score(-Math.log(EPS), target) <= 0) return solve(target, true);
        return 1 / root(x -> score(-Math.log(x), target), EPS, 1, R_TOL);
    }

    /** Bracketed Brent interpolation with a bisection fallback. */
    private static double root(DoubleUnaryOperator f, double a, double b, double tolerance) {
        double fa = f.applyAsDouble(a), fb = f.applyAsDouble(b);
        if (fa * fb > 0) throw new ArithmeticException("Cannot bracket conditional odds ratio");
        double c = a, fc = fa;
        for (int iteration = 0; iteration < 180; iteration++) {
            double previousStep = b - a;
            if (Math.abs(fc) < Math.abs(fb)) {
                a = b; fa = fb;
                b = c; fb = fc;
                c = a; fc = fa;
            }
            double tol = 2 * EPS * Math.abs(b) + tolerance / 2;
            double half = (c - b) / 2;
            if (Math.abs(half) <= tol || fb == 0) return b;
            double step = half;
            if (Math.abs(previousStep) >= tol && Math.abs(fa) > Math.abs(fb)) {
                double s = fb / fa;
                double numerator = (a - b) * s, divisor = 1 - s;
                if (a != c) {
                    double t = fa / fc, u = fb / fc;
                    numerator = s * (2 * half * t * (t - u) - (b - a) * (u - 1));
                    divisor = (t - 1) * (u - 1) * (s - 1);
                }
                if (numerator > 0) divisor = -divisor;
                else numerator = -numerator;
                if (numerator < 1.5 * half * divisor - Math.abs(tol * divisor) / 2
                        && numerator < Math.abs(previousStep * divisor) / 2)
                    step = numerator / divisor;
            }
            a = b; fa = fb;
            b += Math.abs(step) < tol ? Math.copySign(tol, half) : step;
            fb = f.applyAsDouble(b);
            if ((fb > 0) == (fc > 0)) { c = a; fc = fa; }
        }
        throw new ArithmeticException("Conditional odds ratio failed to converge");
    }
}
