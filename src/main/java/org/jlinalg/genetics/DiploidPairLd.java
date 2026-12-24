/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.Objects;
import java.math.BigDecimal;

/** Squared dosage or phased-allele correlation for biallelic diploid hard calls. */
public final class DiploidPairLd {
    private DiploidPairLd() {}

    public enum Estimator { GENOTYPE, HAPLOTYPE }
    public record Result(int individuals, long observations, double rSquared) {}

    public record Test(Result estimate, boolean passes) {}

    /**
     * Test a strict cutoff against the unrounded squared correlation. Missing
     * or invariant calls have an undefined estimate and never pass.
     */
    public static Test above(byte[] left, byte[] right, Estimator estimator, BigDecimal cutoff) {
        Objects.requireNonNull(cutoff);
        if (cutoff.signum()<0 || cutoff.compareTo(BigDecimal.ONE)>0)
            throw new IllegalArgumentException("Expected a cutoff between zero and one");
        return evaluate(left,right,estimator,cutoff);
    }

    private static BigDecimal centered(long n,long product,long x,long y) {
        return BigDecimal.valueOf(n).multiply(BigDecimal.valueOf(product))
                .subtract(BigDecimal.valueOf(x).multiply(BigDecimal.valueOf(y)));
    }

    /**
     * Each genotype is 2 * first allele + second allele; -1 denotes a fully missing call.
     * Haplotype mode requires caller-verified phase consistency across the two sites.
     */
    public static Result compute(byte[] left, byte[] right, Estimator estimator) {
        return evaluate(left,right,estimator,null).estimate();
    }

    private static Test evaluate(byte[] left, byte[] right, Estimator estimator, BigDecimal cutoff) {
        Objects.requireNonNull(estimator);
        if (left.length != right.length) throw new IllegalArgumentException("Sample counts differ");
        int individuals = 0;
        long sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
        for (int i = 0; i < left.length; i++) {
            int a = left[i], b = right[i];
            if (a < -1 || a > 3 || b < -1 || b > 3)
                throw new IllegalArgumentException("Invalid diploid genotype at sample " + (i + 1));
            if (a == -1 || b == -1) continue;
            individuals++;
            int x = Integer.bitCount(a), y = Integer.bitCount(b);
            sx += x;
            sy += y;
            if (estimator == Estimator.HAPLOTYPE) {
                sxx += x;
                syy += y;
                sxy += Integer.bitCount(a & b);
            } else {
                sxx += x * x;
                syy += y * y;
                sxy += x * y;
            }
        }
        long observations = estimator == Estimator.HAPLOTYPE ? 2L * individuals : individuals;
        double vx = (double) observations * sxx - (double) sx * sx;
        double vy = (double) observations * syy - (double) sy * sy;
        double cov = (double) observations * sxy - (double) sx * sy;
        double r2 = vx > 0 && vy > 0 ? cov * cov / (vx * vy) : Double.NaN;
        boolean passes=false;
        if (cutoff!=null) {
            // Products before centering are at most 4 n^2 and exact in binary64 for n <= 40 million.
            // Compare close calls and larger samples using the integer sufficient statistics.
            if (observations>40_000_000L || Math.abs(r2-cutoff.doubleValue())<1e-13) {
                BigDecimal x=centered(observations,sxx,sx,sx), y=centered(observations,syy,sy,sy);
                BigDecimal c=centered(observations,sxy,sx,sy).pow(2), denom=x.multiply(y);
                if (denom.signum()>0) {
                    passes=c.compareTo(denom.multiply(cutoff))>0;
                    r2=c.divide(denom,java.math.MathContext.DECIMAL128).doubleValue();
                } else r2=Double.NaN;
            } else passes=r2>cutoff.doubleValue();
        }
        return new Test(new Result(individuals,observations,r2),passes);
    }
}
