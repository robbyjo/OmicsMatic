/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.Random;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class RoundedFrequencyTest {
    @Test void integerBoundsAgreeWithDirectDecimalEnumeration() {
        var random = new Random(18367);
        for (int decimals = 0; decimals <= 6; decimals++) {
            for (int i = 0; i < 100; i++) {
                int n = 1 + random.nextInt(850);
                var target = i % 2 == 0
                        ? BigDecimal.valueOf(100L * random.nextInt(n + 1))
                            .divide(BigDecimal.valueOf(n), decimals, RoundingMode.HALF_UP)
                        : BigDecimal.valueOf(random.nextInt(10001), 2).setScale(decimals, RoundingMode.HALF_UP);
                var range = new RoundedFrequency(target).counts(n);
                int size = 0;
                for (int k = 0; k <= n; k++) {
                    var printed = BigDecimal.valueOf(100L * k)
                            .divide(BigDecimal.valueOf(n), decimals, RoundingMode.HALF_UP);
                    assertEquals(printed.equals(target), range.contains(k));
                    if (range.contains(k)) size++;
                }
                assertEquals(size, range.size());
                assertEquals(size == 1 ? range.lower() : -1, range.uniqueOrMissing());
            }
        }
    }

    @Test void precisionAndExactEndpointsArePreserved() {
        assertEquals(new RoundedFrequency.Counts(80, 82), new RoundedFrequency(new BigDecimal("25")).counts(323));
        assertEquals(0, new RoundedFrequency(new BigDecimal("25.00")).counts(323).size());
        assertEquals(new RoundedFrequency.Counts(0, 0), new RoundedFrequency(BigDecimal.ZERO).counts(200));
        assertEquals(new RoundedFrequency.Counts(199, 200), new RoundedFrequency(BigDecimal.valueOf(100)).counts(200));
        assertEquals(new BigDecimal("0.00"), RoundedFrequency.fromFraction(new BigDecimal("0.000049999"), 2).percent());
        assertEquals(new BigDecimal("0.01"), RoundedFrequency.fromFraction(new BigDecimal("0.00005"), 2).percent());
        assertEquals(Integer.MAX_VALUE, new RoundedFrequency(new BigDecimal("100.000000")).counts(Integer.MAX_VALUE).upper());
    }

    @Test void invalidRangesAreRejected() {
        for (var s : new String[]{"-0.01", "100.01", "100.0000000", "1E+2"})
            assertThrows(IllegalArgumentException.class, () -> new RoundedFrequency(new BigDecimal(s)));
        assertThrows(IllegalArgumentException.class, () -> RoundedFrequency.fromFraction(new BigDecimal("1.001"), 0));
        assertThrows(IllegalArgumentException.class, () -> new RoundedFrequency(BigDecimal.ONE).counts(0));
    }

    @Test void exactPValuesIncludeDegenerateAndSymmetricTables() {
        assertEquals(1, FisherTables.fisherTwoSidedR(0, 5, 0, 9).probability());
        assertEquals(1, FisherTables.fisherTwoSidedR(5, 0, 9, 0).probability());
        assertEquals(0.475, FisherTables.fisherTwoSidedR(3, 4, 0, 3).probability());
        assertEquals(0.2, FisherTables.fisherTwoSidedR(3, 3, 0, 4).probability());
        assertEquals(0.2, FisherTables.fisherTwoSidedR(4, 0, 3, 3).probability());
        assertThrows(IllegalArgumentException.class, () -> FisherTables.fisherTwoSidedR(0, 0, 5, 7));
        assertThrows(IllegalArgumentException.class, () -> FisherTables.fisherTwoSidedR(-1, 5, 0, 7));
        assertThrows(IllegalArgumentException.class, () -> FisherTables.fisherTwoSidedR(60_000, 1, 50_000, 1));
    }
}
