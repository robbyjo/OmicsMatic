/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Arrays;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class Deseq2ReplacementTest {
    private static Deseq2Cooks design(int... sizes) {
        double[][] x = new double[Arrays.stream(sizes).sum()][sizes.length];
        int row = 0;
        for (int cell = 0; cell < sizes.length; cell++)
            for (int j = 0; j < sizes[cell]; j++) x[row++][cell] = 1;
        return new Deseq2Cooks(x);
    }

    private static double[] ones(int n) {
        double[] factors = new double[n];
        Arrays.fill(factors, 1);
        return factors;
    }

    @Test void replacementAndDiagnosticThresholdsAreDistinct() {
        var cooks = design(7, 3, 2);
        assertEquals(10, cooks.eligibleSamples());
        assertArrayEquals(new boolean[]{true,true,true,true,true,true,true,false,false,false,false,false},
                cooks.replaceable(7));
        assertArrayEquals(new boolean[]{true,true,true,true,true,true,true,true,true,true,false,false},
                cooks.replaceable(3));
        assertArrayEquals(new boolean[12], cooks.replaceable(8));
        assertThrows(IllegalArgumentException.class, () -> cooks.replaceable(2));
        var mask = cooks.replaceable(7);
        mask[0] = false;
        assertTrue(cooks.replaceable(7)[0]);
    }

    @Test void trimsNormalizedCountsAcrossAllSamplesThenRescalesAndTruncates() {
        var cooks = design(7, 3);
        int[] counts = {2000,0,3,4,50,6,7,24,29,500};
        double[] factors = {2,1,1,1,10,1,1,3,1,1};
        double[] distances = {Math.nextUp(cooks.cutoff()),0,Double.NaN,cooks.cutoff(),
                Double.POSITIVE_INFINITY,0,0,0,0,100};
        boolean[] mask = cooks.replaceable(7);
        var original = counts.clone();
        var normalizedBy = factors.clone();
        var diagnostics = distances.clone();
        var r = cooks.replace(counts, factors, distances, mask);
        // Removing 0, 3, 500 and 1000 leaves 4, 5, 6, 7, 8 and 29. Mean = 59/6.
        assertTrue(r.flagged());
        assertArrayEquals(new int[]{19,0,3,4,98,6,7,24,29,500}, r.counts());
        assertArrayEquals(new boolean[]{true,false,false,false,true,false,false,false,false,false}, r.replaced());
        assertArrayEquals(original, counts);
        assertArrayEquals(normalizedBy, factors);
        assertArrayEquals(diagnostics, distances);
        assertArrayEquals(cooks.replaceable(7), mask);
    }

    @Test void exceedanceOutsideReplaceableCellsStillTriggersRowRefit() {
        var cooks = design(7, 2);
        int[] counts = {1,2,3,4,5,6,7,8,999};
        double[] distances = {Double.NaN,0,0,0,0,0,0,0,Double.POSITIVE_INFINITY};
        var r = cooks.replace(counts, ones(9), distances, cooks.replaceable(7));
        assertTrue(r.flagged());
        assertArrayEquals(new boolean[9], r.replaced());
        assertArrayEquals(counts, r.counts());
        assertNotSame(counts, r.counts());
        distances[8] = cooks.cutoff();
        var below = cooks.replace(counts, ones(9), distances, cooks.replaceable(7));
        assertFalse(below.flagged());
        assertArrayEquals(new boolean[9], below.replaced());
        assertNotSame(counts, below.counts());
        assertArrayEquals(counts, below.counts());
    }

    @Test void preservesAssignmentsIncludingUnchangedAndNewlyZeroCounts() {
        var cooks = design(7);
        var mask = cooks.replaceable(7);
        double[] distances = {0,0,0,Double.POSITIVE_INFINITY,0,0,0};
        var unchanged = cooks.replace(new int[]{3,3,3,3,3,3,3}, new double[]{10,10,10,10,10,10,10},
                distances, mask);
        assertTrue(unchanged.flagged());
        assertTrue(unchanged.replaced()[3]);
        assertEquals(3, unchanged.counts()[3]);
        var zero = cooks.replace(new int[]{0,0,0,999,0,0,0}, ones(7), distances, mask);
        assertTrue(zero.flagged());
        assertTrue(zero.replaced()[3]);
        assertArrayEquals(new int[7], zero.counts());
        assertTrue(Double.isNaN(cooks.maskedMaximum(distances, mask)));
    }

    @Test void recomputesMaximumFromOriginalDistancesAfterZeroingWholeEligibleColumns() {
        var cooks = design(7, 3, 2);
        double[] distances = {Double.NaN,1,2,3,4,5,6,.3,.5,.1,Double.POSITIVE_INFINITY,200};
        var original = distances.clone();
        assertEquals(.5, cooks.maskedMaximum(distances, cooks.replaceable(7)));
        // Two unmasked samples remain, but neither contributes to the three-replicate maximum.
        assertEquals(0, cooks.maskedMaximum(distances, cooks.replaceable(3)));
        assertArrayEquals(original, distances);
        distances[7] = Double.NaN;
        assertTrue(Double.isNaN(cooks.maskedMaximum(distances, cooks.replaceable(7))));
        assertTrue(Double.isNaN(design(2,2).maskedMaximum(ones(4), new boolean[4])));
    }

    @Test void rejectsInvalidInputsAndOverflowBeforeIntegerConversion() {
        var cooks = design(5);
        var mask = cooks.replaceable(3);
        double[] distances = {Double.POSITIVE_INFINITY,0,0,0,0};
        int[] counts = {1,2,2,2,2};
        for (double invalid : new double[]{0,-1,Double.NaN,Double.POSITIVE_INFINITY,Double.MIN_VALUE,
                1073741824.0,Double.MAX_VALUE}) {
            double[] factors = {invalid,1,1,1,1};
            assertThrows(IllegalArgumentException.class, () -> cooks.replace(counts, factors, distances, mask));
        }
        var limit = cooks.replace(counts, new double[]{Integer.MAX_VALUE / 2.0,1,1,1,1}, distances, mask);
        assertEquals(Integer.MAX_VALUE, limit.counts()[0]);
        assertThrows(IllegalArgumentException.class, () -> cooks.replace(new int[4], ones(5), distances, mask));
        assertThrows(IllegalArgumentException.class, () -> cooks.replace(counts, ones(4), distances, mask));
        assertThrows(IllegalArgumentException.class, () -> cooks.replace(counts, ones(5), ones(4), mask));
        assertThrows(IllegalArgumentException.class, () -> cooks.maskedMaximum(distances, new boolean[4]));
        assertThrows(IllegalArgumentException.class, () -> cooks.maskedMaximum(null, mask));
        counts[3] = -1;
        assertThrows(IllegalArgumentException.class, () -> cooks.replace(counts, ones(5), distances, mask));
    }
}
