/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.BigInteger;
import java.math.BigDecimal;
import java.math.MathContext;

/** Conditional autosomal HWE, ordered by probability. Mid-p halves the entire tied boundary. */
final class PlinkQcHwe {
    record Result(double p, double logP) {}

    private final long rare, common;
    private final double meanHet, meanRareHom, meanCommonHom, normalization;

    private PlinkQcHwe(long n, long rare) {
        this.rare = rare;
        common = 2 * n - rare;
        meanHet = (double) rare * common / (2 * n);
        meanRareHom = (double) rare * rare / (4 * n);
        meanCommonHom = (double) common * common / (4 * n);
        normalization = remainder(n) + remainder(rare) + remainder(common) - remainder(2 * n);
    }

    static Result test(int homA1, int het, int homA2, boolean midp) {
        if (homA1 < 0 || het < 0 || homA2 < 0)
            throw new IllegalArgumentException("Negative HWE genotype count");
        long n = (long) homA1 + het + homA2;
        long rare = 2L * Math.min(homA1, homA2) + het;
        if (n == 0) return new Result(1, 0); // No calls. The QC report handles availability separately.
        if (rare < 2) return midp ? new Result(0.5, Math.log(0.5)) : new Result(1, 0);
        return new PlinkQcHwe(n, rare).calculate(het, midp);
    }

    private Result calculate(long observed, boolean midp) {
        long lo = rare & 1L;
        long mode = (long) meanHet;
        if ((mode & 1L) != lo) mode--;
        mode = Math.max(lo, mode);
        while (mode > lo && stepSign(mode - 2) <= 0) mode -= 2;
        while (mode < rare && stepSign(mode) > 0) mode += 2;
        boolean plateau = mode < rare && stepSign(mode) == 0;
        if (observed == mode || plateau && observed == mode + 2) {
            if (!midp) return new Result(1, 0);
            double discount = Math.exp(logMass(mode)) * (plateau ? 1 : 0.5);
            return new Result(1 - discount, Math.log1p(-discount));
        }

        // The conditional probabilities are unimodal. Find the first eligible point on the
        // opposite side without walking through the high-mass center of a very large table.
        double logObserved = logMass(observed);
        int direction = observed < mode ? 1 : -1;
        long left = 1, last = (direction > 0 ? rare - mode : mode - lo) / 2;
        long right = last + 1;
        while (left < right) {
            long middle = (left + right) >>> 1;
            long h = mode + direction * 2 * middle;
            if (compare(h, observed, logObserved) > 0) left = middle + 1;
            else right = middle;
        }

        double logP = logObserved + logTailFactor(observed, -direction, midp);
        if (left <= last) {
            long h = mode + direction * 2 * left;
            boolean tied = compare(h, observed, logObserved) == 0;
            double other = (tied ? logObserved : logMass(h)) + logTailFactor(h, direction, midp && tied);
            logP = Math.max(logP, other) + Math.log1p(Math.exp(-Math.abs(logP - other)));
        }
        logP = Math.min(0, logP);
        return new Result(Math.exp(logP), logP);
    }

    // P(h+2) / P(h) = (rare-h)(common-h) / ((h+1)(h+2)).
    private int stepSign(long h) {
        long a = rare - h, b = common - h, c = h + 1, d = h + 2;
        int high = Long.compare(Math.multiplyHigh(a, b), Math.multiplyHigh(c, d));
        return high == 0 ? Long.compareUnsigned(a * b, c * d) : high;
    }

    private int compare(long h, long observed, double logObserved) {
        double delta = logMass(h) - logObserved;
        if (Math.abs(delta) > 1e-12 + 32 * Math.ulp(logObserved)) return Double.compare(delta, 0);
        // Resolve close boundaries by the exact weight ratio. Only short intervals can tie:
        // a product of 2d consecutive integers must supply >=2d+2*v2(d!) factors of 2,
        // while those integers here are below 2^34 and supply at most 2d+33.
        if (Math.abs(h - observed) > 64) {
            // Log rounding can still reverse the ordering. Keep the ratio at higher precision
            // for close long intervals without storing factorial-sized integers.
            var ratio = BigDecimal.ONE;
            var mc = MathContext.DECIMAL128;
            for (long k = Math.min(h, observed); k < Math.max(h, observed); k += 2) {
                var numerator = BigDecimal.valueOf(rare - k).multiply(BigDecimal.valueOf(common - k));
                var denominator = BigDecimal.valueOf(k + 1).multiply(BigDecimal.valueOf(k + 2));
                ratio = ratio.multiply(numerator).divide(denominator, mc);
            }
            int sign = ratio.compareTo(BigDecimal.ONE);
            if (sign != 0) return sign * Long.compare(h, observed);
        }
        BigInteger top = BigInteger.ONE, bottom = BigInteger.ONE;
        for (long k = Math.min(h, observed); k < Math.max(h, observed); k += 2) {
            top = top.multiply(BigInteger.valueOf(rare - k)).multiply(BigInteger.valueOf(common - k));
            bottom = bottom.multiply(BigInteger.valueOf(k + 1)).multiply(BigInteger.valueOf(k + 2));
        }
        return top.compareTo(bottom) * Long.compare(h, observed);
    }

    private double logTailFactor(long h, int direction, boolean halveFirst) {
        double sum = halveFirst ? 0.5 : 1, term = 1, correction = 0;
        while (direction > 0 ? h < rare : h >= 2) {
            double ratio = direction > 0
                    ? ((double) (rare - h) * (common - h)) / ((h + 1.0) * (h + 2))
                    : (h * (h - 1.0)) / ((rare - h + 2.0) * (common - h + 2));
            term *= ratio;
            // Ratios decrease as we move outwards, so the omitted sum is at most term/(1-ratio).
            if (term <= 0.5 * Math.ulp(sum) * (1 - ratio)) break;
            double y = term - correction;
            double next = sum + y;
            correction = (next - sum) - y;
            sum = next;
            h += 2L * direction;
        }
        return Math.log(sum);
    }

    // P(h) = n! rare! common! 2^h / ((2n)! h! r! c!). Evaluate the leading terms
    // as deviances so central probabilities do not lose precision to cancellation.
    private double logMass(long h) {
        long r = (rare - h) / 2, c = (common - h) / 2;
        double deviation = deviance(h, meanHet) + deviance(r, meanRareHom) + deviance(c, meanCommonHom);
        return normalization - remainder(h) - remainder(r) - remainder(c) - deviation;
    }

    /** x log(x/mu) + mu - x, with the atanh series near equality. */
    private static double deviance(long x, double mu) {
        if (x == 0) return mu;
        double v = (x - mu) / (x + mu);
        if (Math.abs(v) > 0.125) return x * Math.log(x / mu) + (mu - x);
        double sum = (x - mu) * v, term = 2 * x * v;
        for (int k = 3; k <= 23; k += 2) {
            term *= v * v;
            double next = sum + term / k;
            if (next == sum) break;
            sum = next;
        }
        return sum;
    }

    /** log(k!) - k log(k) + k. */
    private static double remainder(long k) {
        if (k == 0) return 0;
        if (k < 16) {
            long factorial = 1;
            for (int i = 2; i <= k; ++i) factorial *= i;
            return Math.log(factorial) - k * Math.log(k) + k;
        }
        double z = 1.0 / (k * (double) k);
        return 0.5 * Math.log(2 * Math.PI * k)
                + (1.0/12 + z * (-1.0/360 + z * (1.0/1260 + z * (-1.0/1680
                + z * (1.0/1188 - z * 691.0/360360))))) / k;
    }
}
