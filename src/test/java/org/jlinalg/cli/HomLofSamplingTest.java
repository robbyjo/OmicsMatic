/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Map;
import java.util.SplittableRandom;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.HomLofSampling.*;
import static org.junit.jupiter.api.Assertions.*;

class HomLofSamplingTest {
    @Test void endpointsAndNondivisibleSteps() {
        assertArrayEquals(new int[]{0, 1}, grid(1, Integer.MAX_VALUE));
        assertArrayEquals(new int[]{0, 2, 4}, grid(4, 2));
        assertArrayEquals(new int[]{0, 2, 4, 5}, grid(5, 2));
        assertThrows(IllegalArgumentException.class, () -> grid(Integer.MAX_VALUE, 1));
    }

    @Test void allSubsetsOfTwelvePeopleAtEachThreshold() {
        for (int k : new int[]{1, 2, 10}) {
            int[] totals = new int[13], draws = new int[13];
            for (int subset = 0; subset < 4096; subset++) {
                int size = Integer.bitCount(subset);
                draws[size]++;
                for (int mask : new int[]{1, 3, 511, 1023, 2047, 4095, 12})
                    if (Integer.bitCount(subset & mask) >= k) totals[size]++;
            }
            var hist = histogram(new int[]{1, 2, 9, 10, 11, 12, 2});
            for (int size = 0; size <= 12; size++)
                assertEquals((double) totals[size] / draws[size], expected(12, size, k, hist), 1e-12);
        }
    }

    @Test void extremeTailsAndSupport() {
        assertEquals(1e-7, expected(10_000_000, 1, 1, Map.of(1, 1)), 1e-18);
        assertEquals(1, expected(173303, 173302, 10, Map.of(11, 1)));
        assertThrows(IllegalArgumentException.class, () -> expected(4, 5, 1, Map.of()));
    }

    @Test void noCarriersAndInvalidSizes() {
        int[][] rows = {{}, {}, {}};
        var moments = simulate(rows, 0, new int[]{0, 1, 3}, new int[]{1, 2}, 10, new SplittableRandom(7));
        for (var row : moments) for (var m : row) {
            assertEquals(10, m.size());
            assertEquals(0, m.mean());
            assertEquals(0, m.sd());
        }
        for (int[] sizes : new int[][]{{1, 0}, {1, 1}, {-1}, {4}})
            assertThrows(IllegalArgumentException.class, () ->
                    simulate(rows, 0, sizes, new int[]{1}, 2, new SplittableRandom(1)));
    }

    @Test void sdUsesSampleDivisor() {
        var m = new Moment();
        for (int x : new int[]{4, 2, 3}) m.add(x);
        assertEquals(3, m.mean());
        assertEquals(1, m.sd());
    }
}
