/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.Objects;

/** A displayed percentage. Its scale records the precision of the display. */
public record RoundedFrequency(BigDecimal percent) {
    public RoundedFrequency {
        Objects.requireNonNull(percent, "percent");
        if (percent.scale() < 0 || percent.scale() > 6 || percent.signum() < 0
                || percent.compareTo(BigDecimal.valueOf(100)) > 0)
            throw new IllegalArgumentException("Use a percentage from 0 to 100 with zero to six decimal places");
    }

    /** Convert the underlying fraction directly to the target display without intermediate rounding. */
    public static RoundedFrequency fromFraction(BigDecimal fraction, int decimals) {
        if (decimals < 0 || decimals > 6 || fraction.signum() < 0 || fraction.compareTo(BigDecimal.ONE) > 0)
            throw new IllegalArgumentException("Use a fraction in [0,1] and zero to six percent decimal places");
        return new RoundedFrequency(fraction.movePointRight(2).setScale(decimals, RoundingMode.HALF_UP));
    }

    /** Inclusive bounds. A lower endpoint above the upper endpoint means no count is possible. */
    public record Counts(int lower, int upper) {
        public int size() { return Math.max(0, upper - lower + 1); }
        public boolean contains(int count) { return lower <= count && count <= upper; }
        public int uniqueOrMissing() { return lower == upper ? lower : -1; }
    }

    /** Find every integer numerator that prints this percentage under decimal half-up rounding. */
    public Counts counts(int denominator) {
        if (denominator <= 0) throw new IllegalArgumentException("Use a positive denominator");
        long scale = 100;
        for (int i = 0; i < percent.scale(); i++) scale *= 10;
        long value = percent.unscaledValue().longValueExact();
        // k/n is in [(2v-1)/(2s), (2v+1)/(2s)). The right endpoint is open,
        // even on an exact half-step. Products fit a long for any positive int denominator.
        long bottom = Math.max(0, (2 * value - 1) * denominator);
        long top = (2 * value + 1) * denominator;
        return new Counts((int) ((bottom + 2 * scale - 1) / (2 * scale)),
                (int) Math.min(denominator, (top - 1) / (2 * scale)));
    }
}
