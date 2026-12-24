/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

/**
 * Single-pass AoUPRS 0.2.6 hard-call accumulation. Supply allele indices in the row's
 * global allele order. Use -1 for an absent effect allele or for both missing calls.
 * Distinguish missing calls from sparse entries before selecting the representation.
 */
public final class AouPrs {
    public enum Mode { MT, VDS_GT, VDS_LOCAL }

    private final Mode mode;
    private final double[] sums;
    private final long[] defined;
    private long missing, discordant;

    public AouPrs(Mode mode, int samples) {
        if (mode == null || samples < 1) throw new IllegalArgumentException("Specify representation and sample count");
        this.mode = mode;
        sums = new double[samples];
        defined = new long[samples];
    }

    /** Returns -1 when the weighted count is undefined and the sample denominator must not increase. */
    public static int dose(Mode mode, int effect, int first, int second) {
        if (mode == null || effect < -1 || first < -1 || second < -1 || (first == -1) != (second == -1))
            throw new IllegalArgumentException("Expected two allele indices or a fully missing call");
        // AoUPRS annotates by locus. Unmatched effect alleles reach the defined zero default.
        if (effect == -1) return 0;
        if (first == -1) return mode == Mode.MT ? -1 : effect == 0 ? 2 : 0;
        if (mode == Mode.VDS_LOCAL)
            return (first == effect ? 1 : 0) + (second == effect ? 1 : 0);
        // The GT paths use call categories, even at multiallelic loci.
        if (first != second) return 1;
        return (first == 0) == (effect == 0) ? 2 : 0;
    }

    /** Accumulate one row for one sample. Caller bounds allele indices to the row. */
    public void add(int sample, int effect, double weight, int first, int second) {
        if (!Double.isFinite(weight)) throw new IllegalArgumentException("Nonfinite score weight");
        int copies = dose(mode, effect, first, second);
        if (first < 0) missing++;
        if (copies < 0) return;
        if (mode != Mode.VDS_LOCAL && first >= 0 && effect >= 0
                && copies != (first == effect ? 1 : 0) + (second == effect ? 1 : 0)) discordant++;
        double value = sums[sample] + copies * weight;
        if (!Double.isFinite(value)) throw new ArithmeticException("Nonfinite raw score. Check weights and scale");
        sums[sample] = value;
        defined[sample]++;
    }

    public double sum(int sample) { return sums[sample]; }
    public long count(int sample) { return defined[sample]; }
    public long missingCalls() { return missing; }
    public long categoryDifferences() { return discordant; }
}
