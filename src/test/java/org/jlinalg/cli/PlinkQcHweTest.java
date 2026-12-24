/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.math.BigInteger;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class PlinkQcHweTest {
    private static BigInteger choose(int n, int k) {
        BigInteger v = BigInteger.ONE;
        for (int i = 1; i <= Math.min(k, n - k); ++i)
            v = v.multiply(BigInteger.valueOf(n + 1L - i)).divide(BigInteger.valueOf(i));
        return v;
    }

    private static BigInteger weight(int n, int copies, int h) {
        return choose(n, h).multiply(choose(n - h, (copies - h) / 2)).shiftLeft(h);
    }

    // Independently enumerate all conditional genotype configurations using integer weights.
    private static double reference(int a, int het, int b, boolean midp) {
        int n = a + het + b, copies = 2 * Math.min(a, b) + het;
        BigInteger obs = weight(n, copies, het);
        BigInteger tail = BigInteger.ZERO, total = BigInteger.ZERO;
        for (int h = copies % 2; h <= copies; h += 2) {
            BigInteger w = weight(n, copies, h);
            if (w.compareTo(obs) <= 0) tail = tail.add(midp && w.equals(obs) ? w : w.shiftLeft(1));
            total = total.add(w.shiftLeft(1));
        }
        return tail.doubleValue() / total.doubleValue();
    }

    @Test void allSmallConditionalDistributionsMatchIntegerEnumeration() {
        for (int n = 1; n <= 24; n++) {
            for (int a = 0; a <= n; a++) {
                for (int h = 0; h <= n - a; h++) {
                    int b = n - a - h;
                    for (boolean midp : new boolean[]{false, true}) {
                        double expected = reference(a, h, b, midp);
                        var actual = PlinkQcHwe.test(a, h, b, midp);
                        String counts = a + "/" + h + "/" + b + " midp=" + midp;
                        assertEquals(expected, actual.p(), expected * 6e-14, counts);
                        assertEquals(Math.log(expected), actual.logP(), 6e-14, counts);
                        assertEquals(actual, PlinkQcHwe.test(b, h, a, midp), counts);
                    }
                }
            }
        }
    }

    @Test void equalModesBothContributeHalfToMidP() {
        assertEquals(weight(63, 41, 27), weight(63, 41, 29));
        assertEquals(1, PlinkQcHwe.test(6, 29, 28, false).p());
        var low = PlinkQcHwe.test(7, 27, 29, true);
        var high = PlinkQcHwe.test(6, 29, 28, true);
        assertEquals(reference(6, 29, 28, true), high.p(), 1e-14);
        assertEquals(low, high);
    }

    @Test void noCallsMonomorphicAndSingletonHaveExplicitBoundaryBehavior() {
        assertEquals(new PlinkQcHwe.Result(1, 0), PlinkQcHwe.test(0, 0, 0, true));
        assertEquals(new PlinkQcHwe.Result(1, 0), PlinkQcHwe.test(0, 0, 0, false));
        assertEquals(1, PlinkQcHwe.test(1000, 0, 0, false).p());
        assertEquals(0.5, PlinkQcHwe.test(1000, 0, 0, true).p());
        assertEquals(0.5, PlinkQcHwe.test(0, 1, 999, true).p());
        assertThrows(IllegalArgumentException.class, () -> PlinkQcHwe.test(-1, 2, 3, false));
        assertThrows(IllegalArgumentException.class, () -> PlinkQcHwe.test(1, -2, 3, true));
        assertThrows(IllegalArgumentException.class, () -> PlinkQcHwe.test(1, 2, -3, false));
    }

    @Test void finiteLogProbabilitiesSurviveUnderflow() {
        // With equal numbers of the two homozygotes and no heterozygotes, only h=0 is in the tail.
        // P = choose(n,n/2) / choose(2n,n). Compute logs from the leading 52 bits.
        int n = 2000;
        double expected = log(choose(n, n/2)) - log(choose(2*n, n));
        var exact = PlinkQcHwe.test(n/2, 0, n/2, false);
        var mid = PlinkQcHwe.test(n/2, 0, n/2, true);
        assertEquals(0, exact.p());
        assertEquals(expected, exact.logP(), 2e-12);
        assertEquals(expected - Math.log(2), mid.logP(), 2e-12);
    }

    private static double log(BigInteger value) {
        int shift = Math.max(0, value.bitLength() - 52);
        return Math.log(value.shiftRight(shift).doubleValue()) + shift * Math.log(2);
    }

    @Test void largeCountsAndRareAlleleLimits() {
        var extreme = PlinkQcHwe.test(1_000_000_000, 0, 1_000_000_000, false);
        assertEquals(0, extreme.p());
        assertEquals((-2_000_000_000.0 + 0.5) * Math.log(2), extreme.logP(), 1e-6);
        // A single minor homozygote has probability 1/(2n-1).
        assertEquals(1.0 / 3_999_999_999L, PlinkQcHwe.test(1, 0, 1_999_999_999, false).p(), 1e-22);
        var a = PlinkQcHwe.test(250001, 501232, 250000, false);
        assertTrue(a.p() > 0 && a.p() < 1);
        assertEquals(a, PlinkQcHwe.test(250000, 501232, 250001, false));
    }
}
