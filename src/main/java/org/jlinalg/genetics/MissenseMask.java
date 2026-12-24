/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.math.BigDecimal;
import java.util.*;

/** Bounds on five predictions for a single allele, gene and selected transcript. */
public final class MissenseMask {
    public enum State {
        YES("1"), NO("0"), UNKNOWN("NA");
        private final String code;
        State(String code) { this.code = code; }
        public String code() { return code; }
        static State of(boolean b) { return b ? YES : NO; }
        public State and(State other) {
            Objects.requireNonNull(other);
            if (this == NO || other == NO) return NO;
            return this == YES && other == YES ? YES : UNKNOWN;
        }
    }

    public enum Group { PLOF, FIVE, ANY, ALL, PLOF_FIVE, PLOF_ANY, PLOF_ALL }
    public enum CallClass { PLOF, FIVE, SOME, ZERO, UNRESOLVED, OTHER }

    public enum Profile {
        P152_METHODS(true, "0.01", "0.005", "0.001", "0.0001"),
        P152_RESULTS(false, "0.01", "0.001", "0.0001", "0.00001"),
        P127_REGENIE(false, "0.01", "0.001", "0.00001"),
        P127_META(false, "0.01", "0.005", "0.001", "0.00001");

        private final boolean inclusive;
        private final List<BigDecimal> cutoffs;
        Profile(boolean inclusive, String... limits) {
            this.inclusive = inclusive;
            cutoffs = Arrays.stream(limits).map(BigDecimal::new).toList();
        }
        public int bins() { return cutoffs.size() + 1; }
        public String label(int i) {
            if (i == cutoffs.size()) return "SINGLETON";
            return (inclusive ? "LE_" : "LT_") + cutoffs.get(i).toPlainString();
        }
        /** Null AAF or alternate count affects only the corresponding criterion. */
        public State eligible(int i, BigDecimal frequency, Long altCount) {
            if (i == cutoffs.size()) {
                if (altCount == null) return State.UNKNOWN;
                if (altCount < 1) throw new IllegalArgumentException("Expected a positive alternate count");
                return State.of(altCount == 1);
            }
            BigDecimal cutoff = cutoffs.get(i);
            if (frequency == null) return State.UNKNOWN;
            if (frequency.signum() <= 0 || frequency.compareTo(BigDecimal.ONE) > 0)
                throw new IllegalArgumentException("Expected observed alternate frequency in (0,1]");
            int c = frequency.compareTo(cutoff);
            return State.of(c < 0 || inclusive && c == 0);
        }
    }

    private static final Set<String> LOSS = Set.of("stop_gained", "start_lost", "stop_lost",
            "frameshift_variant", "splice_donor_variant", "splice_acceptor_variant");
    private final boolean plof, missense, zeroOnly;
    private final int min, max;

    /** The six predicted loss terms take precedence in compound consequences. */
    public MissenseMask(Set<String> consequences, boolean zeroOnly, State... votes) {
        if (consequences.isEmpty() || votes.length != 5)
            throw new IllegalArgumentException("Supply consequences and exactly five calls");
        plof = !Collections.disjoint(LOSS, consequences);
        missense = !plof && consequences.contains("missense_variant");
        this.zeroOnly = zeroOnly;
        int positive = 0, unknown = 0;
        for (State vote : votes) {
            switch (vote) {
                case YES -> positive++;
                case UNKNOWN -> unknown++;
                case NO -> { }
            }
        }
        min = missense ? positive : 0;
        max = missense ? positive + unknown : 0;
    }

    public boolean missense() { return missense; }
    public int minPositive() { return min; }
    public int maxPositive() { return max; }

    private State atLeast(int n) {
        if (min >= n) return State.YES;
        return max < n ? State.NO : State.UNKNOWN;
    }
    public State zero() {
        if (!missense || min > 0) return State.NO;
        return max == 0 ? State.YES : State.UNKNOWN;
    }
    public State member(Group group) {
        return switch (group) {
            case PLOF -> State.of(plof);
            case FIVE -> atLeast(5);
            case ANY -> atLeast(1);
            case ALL -> zeroOnly ? zero() : State.of(missense);
            case PLOF_FIVE -> plof ? State.YES : atLeast(5);
            case PLOF_ANY -> plof ? State.YES : atLeast(1);
            case PLOF_ALL -> plof ? State.YES : member(Group.ALL);
        };
    }
    public CallClass classification() {
        if (plof) return CallClass.PLOF;
        if (!missense) return CallClass.OTHER;
        if (max == 0) return CallClass.ZERO;
        if (min == 5) return CallClass.FIVE;
        return min > 0 && max < 5 ? CallClass.SOME : CallClass.UNRESOLVED;
    }
}
