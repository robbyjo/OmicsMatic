/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

/** Two-sided, probability-ordered Fisher tests for PLINK 1.9 models and differential missingness. */
public final class PlinkFisher {
    private PlinkFisher() {}

    /** logP remains informative when the double representation of p underflows. */
    public record Result(double p, double logP) {}

    private static final Result ONE = new Result(1,0);
    // Relative mass tolerance used by fisher22 in the October 2023 PLINK 1.9 source.
    private static final double TIE = 0x1.0p-40;

    /** Counts by phenotype row, with the tested genotype group in the first column.
     * A zero margin has just one possible conditional table and returns probability one.
     */
    public static Result test(int a, int b, int c, int d) {
        return test(a,b,c,d,false);
    }

    /**
     * With midP enabled, give half weight to every table tied with the observed
     * probability. This includes a possible second mode. A zero margin gives
     * mid-P 0.5 since the conditional distribution has just one table.
     */
    public static Result test(int a, int b, int c, int d, boolean midP) {
        if ((a | b | c | d) < 0 || (long)a + b + c + d > Integer.MAX_VALUE)
            throw new IllegalArgumentException("Require nonnegative counts with total at most 2147483647");
        // Permute columns so the mode is at or to the right of the observed first cell.
        if ((long)a*d > (long)b*c) return test(b,a,d,c,midP);
        if (!midP && (long)b*c <= (a+1L)*(d+1L)) return ONE;

        // PLINK fisher22 starts just below 1 for its strict mid-P tie comparisons.
        // Keep the original unit scale for the ordinary two-sided test.
        double observed = midP ? 1 - TIE : 1;
        int ties = 1;
        double tail = observed, mass = observed;
        for (int j = 0; j < Math.min(a,d); j++) {
            mass *= (double)(a-j)*(d-j) / ((double)(b+j+1)*(c+j+1));
            if (tail + mass == tail) break;
            tail += mass;
        }
        // Moving right, retain the heavier center separately. Rescale by exact powers of two
        // so both the return to the opposite tail and extremely small log P remain resolvable.
        double center = 0;
        int shift = 0, centerShift = 0;
        mass = observed;
        for (int j = 0; j < Math.min(b,c); j++) {
            mass *= (double)(b-j)*(c-j) / ((double)(a+j+1)*(d+j+1));
            if (mass > 0x1p500) {
                mass *= 0x1p-480;
                shift += 480;
                if (shift > centerShift) {
                    center *= 0x1p-480;
                    centerShift = shift;
                }
            } else if (shift > 0 && mass < 0x1p-450) {
                mass *= 0x1p480;
                shift -= 480;
            }
            if (shift == 0 && (midP ? mass < 1 : mass <= 1 + TIE)) {
                // At most one other table ties, on the opposite side of the mode.
                if (midP && mass > 1 - 2*TIE) ties = 2;
                if (tail + mass == tail) break;
                tail += mass;
            } else {
                center += shift == centerShift ? mass : Math.scalb(mass,shift-centerShift);
            }
        }
        if (!midP && center == 0) return ONE;
        double denominator = center + Math.scalb(tail,-centerShift);
        // Subtract from the unscaled numerator to preserve the log of tiny tails.
        if (midP) tail -= 0.5 * observed * ties;
        double p = Math.scalb(tail / denominator,-centerShift);
        double logP = p >= Double.MIN_NORMAL ? Math.log(p)
                : Math.log(tail) - Math.log(denominator) - centerShift * Math.log(2);
        return new Result(p,logP);
    }
}
