/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.Arrays;
import java.util.Comparator;
import java.util.Objects;
import jdistlib.Binomial;

/** Exact tests of aggregate success counts. Log probabilities are natural logarithms. */
public final class BinomialEnrichment {
    private BinomialEnrichment() {}

    /** GREATER and LESS include the observation. STRICT_GREATER is the exclusive survival function. */
    public enum Tail { GREATER, LESS, TWO_SIDED, STRICT_GREATER }

    /** Returns log P, with negative infinity reserved for a mathematically impossible tail. */
    public static double logProbability(int x, int n, double p, Tail tail) {
        Objects.requireNonNull(tail, "tail");
        if (n < 1 || x < 0 || x > n || !(p >= 0 && p <= 1))
            throw new IllegalArgumentException("Require 0 <= successes <= trials, positive trials and probability in [0,1]");
        if (tail == Tail.STRICT_GREATER) {
            if (x == n) return Double.NEGATIVE_INFINITY;
            return logProbability(x + 1, n, p, Tail.GREATER);
        }
        if (p == 0 || p == 1) {
            int certain = p == 0 ? 0 : n;
            return (tail == Tail.LESS ? certain <= x : tail == Tail.GREATER ? certain >= x : certain == x)
                    ? 0 : Double.NEGATIVE_INFINITY;
        }
        double logP = switch (tail) {
            case LESS -> lower(x, n, p);
            case GREATER -> upper(x, n, p);
            case TWO_SIDED -> twoSided(x, n, p);
            default -> throw new AssertionError();
        };
        if (!Double.isFinite(logP) || logP > 1e-12)
            throw new ArithmeticException("Could not resolve the binomial log tail");
        return Math.min(0, logP);
    }

    private static double lower(int k, int n, double p) {
        if (k == n) return 0;
        if (k == 0) return n * Math.log1p(-p);
        return Binomial.cumulative(k, n, p, true, true);
    }

    private static double upper(int k, int n, double p) {
        if (k == 0) return 0;
        if (k == n) return n * Math.log(p);
        return Binomial.cumulative(k - 1, n, p, false, true);
    }

    private static double logMass(int k, int n, double p) {
        double value = Binomial.density(k, n, p, true);
        if (!Double.isFinite(value)) throw new ArithmeticException("Could not resolve the binomial mass");
        return value;
    }

    // Match binom.test's probability ordering and relative tolerance. Across the mode,
    // the PMF is monotone, so binary search suffices even for a very large trial count.
    private static double twoSided(int k, int n, double p) {
        int mode = Math.min(n, (int) Math.floor((n + 1.0) * p));
        double threshold = logMass(k, n, p) + Math.log1p(1e-7);
        if (logMass(mode, n, p) <= threshold) return 0;
        boolean left = k < mode;
        long lo = left ? mode : -1, hi = left ? n + 1L : mode;
        while (hi - lo > 1) {
            int mid = (int) (lo + (hi - lo) / 2);
            if ((logMass(mid, n, p) <= threshold) == left) hi = mid;
            else lo = mid;
        }
        double a = left ? lower(k, n, p) : upper(k, n, p);
        if (left ? hi > n : lo < 0) return a;
        double b = left ? upper((int) hi, n, p) : lower((int) lo, n, p);
        return Math.max(a, b) + Math.log1p(Math.exp(-Math.abs(a - b)));
    }

    /**
     * Benjamini-Hochberg adjusted log probabilities in input order.
     * Any unrepresented tests in the declared family are treated as P = 1.
     */
    public static double[] adjustLogBH(double[] logP, int total) {
        if (total < logP.length || total < 1)
            throw new IllegalArgumentException("Family size must cover all supplied hypotheses");
        Integer[] order = new Integer[logP.length];
        for (int i = 0; i < order.length; i++) {
            if (!(logP[i] <= 0)) throw new IllegalArgumentException("Require nonpositive log probabilities");
            order[i] = i;
        }
        Arrays.sort(order, Comparator.comparingDouble(i -> logP[i]));
        double[] result = new double[order.length];
        double previous = 0;
        for (int i = order.length - 1; i >= 0; i--) {
            int k = order[i];
            previous = Math.min(previous, logP[k] + Math.log((double) total / (i + 1)));
            result[k] = previous;
        }
        return result;
    }
}
