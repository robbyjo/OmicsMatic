/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;

import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;

final class PgsDecilesTest {
    @Test void largerBinsComeFirstAndIntervalsAreNotClipped() {
        double[] x = new double[23];
        int[] y = new int[23];
        for (int i = 0; i < x.length; i++) {
            x[i] = 22 - i;
            y[i] = i % 2;
        }
        var bins = PgsDeciles.summarize(x, y);
        assertEquals(10, bins.size());
        assertArrayEquals(new int[]{3,3,3,2,2,2,2,2,2,2},
                bins.stream().mapToInt(PgsDeciles.Bin::total).toArray());
        assertArrayEquals(new int[]{1,2,1,1,1,1,1,1,1,1},
                bins.stream().mapToInt(PgsDeciles.Bin::cases).toArray());
        assertArrayEquals(new double[]{1,4,7,9.5,11.5,13.5,15.5,17.5,19.5,21.5},
                bins.stream().mapToDouble(PgsDeciles.Bin::mean).toArray());
        var first = bins.get(0);
        assertEquals(1, first.decile());
        assertEquals(1.0 / 3, first.prevalence());
        assertEquals(Math.sqrt(2.0 / 27), first.se(), 1e-15);
        assertEquals(first.prevalence() - 1.96 * first.se(), first.lower());
        assertEquals(first.prevalence() + 1.96 * first.se(), first.upper());
        assertTrue(first.lower() < 0);
        assertTrue(bins.get(1).upper() > 1);
    }

    @Test void tiesAcrossMergesUseInputOrderEvenForSignedZero() {
        double[] x = {0, 7, 0, -0.0, 8, 3, 4, -0.0, 5, 6, 2, 1};
        int[] y = {1, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        double[] originalX = x.clone();
        int[] originalY = y.clone();
        var bins = PgsDeciles.summarize(x, y);
        assertEquals(2, bins.get(0).cases());
        assertEquals(0, bins.get(1).cases());
        assertEquals(1, bins.get(2).mean());
        assertArrayEquals(originalX, x);
        assertArrayEquals(originalY, y);
    }

    @Test void omitIncompletePairsBeforeRankingAndUseOnlyOccupiedBins() {
        var bins = PgsDeciles.summarize(
                new double[]{4, 1, Double.NaN, 3, 2, Double.NaN},
                new int[]{1, -1, 1, 0, 1, -1});
        assertEquals(List.of(
                new PgsDeciles.Bin(1, 2, 1, 1, 1, 0, 1, 1),
                new PgsDeciles.Bin(2, 3, 0, 1, 0, 0, 0, 0),
                new PgsDeciles.Bin(3, 4, 1, 1, 1, 0, 1, 1)), bins);
        assertTrue(PgsDeciles.summarize(new double[]{Double.NaN, 2}, new int[]{1,-1}).isEmpty());
        assertTrue(PgsDeciles.summarize(new double[0], new int[0]).isEmpty());
    }

    @Test void constantScoresStillSplitAndFiniteMeansSurviveOverflow() {
        double[] values = new double[20];
        Arrays.fill(values, Double.MAX_VALUE);
        var bins = PgsDeciles.summarize(values, new int[20]);
        assertEquals(10, bins.size());
        for (int i = 0; i < bins.size(); i++)
            assertEquals(new PgsDeciles.Bin(i + 1, Double.MAX_VALUE, 0, 2, 0, 0, 0, 0), bins.get(i));
    }

    @Test void rejectMalformedInputsEvenWhenTheOtherFieldIsMissing() {
        assertThrows(IllegalArgumentException.class,
                () -> PgsDeciles.summarize(new double[]{1}, new int[0]));
        for (int y : new int[]{-2,2})
            assertThrows(IllegalArgumentException.class,
                    () -> PgsDeciles.summarize(new double[]{Double.NaN}, new int[]{y}));
        for (double x : new double[]{Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY})
            assertThrows(IllegalArgumentException.class,
                    () -> PgsDeciles.summarize(new double[]{x}, new int[]{-1}));
    }
}
