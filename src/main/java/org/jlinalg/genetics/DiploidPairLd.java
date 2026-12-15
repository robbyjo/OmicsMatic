/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.util.Objects;

/** Squared dosage or phased-allele correlation for biallelic diploid hard calls. */
public final class DiploidPairLd {
    private DiploidPairLd() {}

    public enum Estimator { GENOTYPE, HAPLOTYPE }
    public record Result(int individuals, long observations, double rSquared) {}

    /**
     * Each genotype is 2 * first allele + second allele; -1 denotes a fully missing call.
     * Haplotype mode requires caller-verified phase consistency across the two sites.
     */
    public static Result compute(byte[] left, byte[] right, Estimator estimator) {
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
        return new Result(individuals, observations, r2);
    }
}
