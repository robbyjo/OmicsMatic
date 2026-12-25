/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.coloc;

import java.math.BigDecimal;
import java.math.BigInteger;
import java.math.MathContext;
import java.util.Objects;

/** P097 detection-weighted most likely hypotheses and the separate replication rule. */
public final class PeptideColocalization {
    private PeptideColocalization() {}

    public enum Hypothesis { H0, H1, H2, H3, H4 }

    /** Compare decimal probabilities. Do not break ties by column order. */
    public static Hypothesis winner(BigDecimal... p) {
        if (p.length != 5) throw new IllegalArgumentException("Supply all five probabilities H0 through H4");
        int best = 0;
        boolean tie = false;
        BigDecimal sum = BigDecimal.ZERO;
        for (int i = 0; i < p.length; i++) {
            BigDecimal x = p[i];
            if (x == null || x.signum() < 0 || x.compareTo(BigDecimal.ONE) > 0 || Math.abs((long)x.scale()) > 4096)
                throw new IllegalArgumentException("Expected finite probabilities in [0,1] with bounded scale");
            sum = sum.add(x);
            if (i == 0) continue;
            int cmp = x.compareTo(p[best]);
            if (cmp > 0) {
                best = i;
                tie = false;
            } else if (cmp == 0) tie = true;
        }
        if (sum.subtract(BigDecimal.ONE).abs().compareTo(new BigDecimal("1e-8")) > 0)
            throw new IllegalArgumentException("H0 through H4 must sum to one within 1e-8");
        if (tie) throw new IllegalArgumentException("Tied maximum. Supply full-precision probabilities or a documented winner");
        return Hypothesis.values()[best];
    }

    /** Each analyzed peptide contributes its full detection count exactly once. */
    public static final class Totals {
        private final BigInteger[] counts = {BigInteger.ZERO, BigInteger.ZERO, BigInteger.ZERO,
                BigInteger.ZERO, BigInteger.ZERO};
        private BigInteger total = BigInteger.ZERO;
        private long peptides;

        public void add(Hypothesis h, long detections) {
            if (detections <= 0) throw new IllegalArgumentException("Require positive peptide detection counts");
            int i = Objects.requireNonNull(h).ordinal();
            peptides = Math.incrementExact(peptides);
            BigInteger n = BigInteger.valueOf(detections);
            counts[i] = counts[i].add(n);
            total = total.add(n);
        }

        public long peptides() { return peptides; }
        public BigInteger total() { return total; }
        public BigInteger detections(Hypothesis h) { return counts[h.ordinal()]; }
        public BigDecimal fraction(Hypothesis h) { return ratio(detections(h)); }
        public BigDecimal either() { return ratio(detections(Hypothesis.H3).add(detections(Hypothesis.H4))); }

        private BigDecimal ratio(BigInteger n) {
            if (total.signum() == 0) throw new IllegalStateException("No eligible peptide detections");
            return new BigDecimal(n).divide(new BigDecimal(total), MathContext.DECIMAL128);
        }
    }

    /** Test against 5e-8 / 1980 without rounding the cutoff. Check aligned effect signs separately. */
    public static boolean passes(Hypothesis winner, BigDecimal jointP) {
        if (jointP == null || jointP.signum() < 0 || jointP.compareTo(BigDecimal.ONE) > 0)
            throw new IllegalArgumentException("Supply the joint P value in [0,1]");
        return Objects.requireNonNull(winner) == Hypothesis.H4
                && jointP.multiply(BigDecimal.valueOf(1980)).compareTo(new BigDecimal("5e-8")) < 0;
    }
}
