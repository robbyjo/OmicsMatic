/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class GatkSegmentCallerTest {
    private static final double LOG2_ONE_AND_HALF = Math.log(1.5) / Math.log(2);

    private static GatkSegmentCaller.Result standard(double... log2) {
        int[] lengths = new int[log2.length];
        Arrays.fill(lengths, 500);
        return GatkSegmentCaller.call(lengths, log2, .9, 1.1, 2, 2);
    }

    @Test void weightByPhysicalSpanAndUseSegmentCountForSampleCorrection() {
        int[] lengths = {1, 2, 1, 5000, 30000};
        double[] log2 = {-1, 0, 1, -3, 2};
        var result = GatkSegmentCaller.call(lengths, log2, .5, 2, 2, 1);
        assertEquals(3, result.initialCount());
        assertEquals(3, result.retainedCount());
        assertEquals(1.125, result.initialMean());
        assertEquals(1.125, result.mean());
        assertEquals(Math.sqrt(57.0 / 128), result.initialSd(), 1e-15);
        assertEquals(result.initialSd(), result.sd());
        assertArrayEquals(new String[]{"0", "0", "0", "-", "+"}, result.calls());
        assertArrayEquals(new int[]{1, 2, 1, 5000, 30000}, lengths);
        assertArrayEquals(new double[]{-1, 0, 1, -3, 2}, log2);
    }

    @Test void chromosomeSpansCanSumBeyondAnInt() {
        int length = Integer.MAX_VALUE;
        var result = GatkSegmentCaller.call(new int[]{length, length}, new double[]{-1, 0}, .5, 1, 2, 2);
        assertEquals(.75, result.mean());
        assertEquals(Math.sqrt(.125), result.sd());
    }

    @Test void trimOnceAndKeepTheTrimmedNeutralCall() {
        int[] lengths = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
        double[] log2 = {-1, 0, 0, 0, 0, 0, 0, 1, -2, 2};
        var result = GatkSegmentCaller.call(lengths, log2, .5, 2, 2, 2);
        assertEquals(8, result.initialCount());
        assertEquals(7, result.retainedCount());
        assertEquals(17.0 / 16, result.initialMean());
        assertEquals(Math.sqrt(39.0 / 224), result.initialSd(), 1e-15);
        assertEquals(6.5 / 7, result.mean(), 1e-15);
        assertEquals(Math.sqrt(1.0 / 28), result.sd(), 1e-15);
        assertTrue(result.mean() - .5 > 2 * result.sd());
        assertArrayEquals(new String[]{"0", "0", "0", "0", "0", "0", "0", "0", "-", "+"}, result.calls());
    }

    @Test void bothBandEdgesAndExactOutlierLimitAreIncludedCallingLimitIsStrict() {
        int[] lengths = {1, 1, 1, 1, 1, 1};
        double[] log2 = {-1, 0, LOG2_ONE_AND_HALF, 1, -2, 2};
        var upper = GatkSegmentCaller.call(lengths, log2, .5, 1.5, 1, 2);
        assertEquals(3, upper.initialCount());
        assertEquals(3, upper.retainedCount());
        assertEquals(1, upper.mean());
        assertEquals(.5, upper.sd());
        assertArrayEquals(new String[]{"0", "0", "0", "0", "0", "+"}, upper.calls());
        var lower = GatkSegmentCaller.call(lengths, log2, .5, 1.5, 1, 1.5);
        assertArrayEquals(new String[]{"0", "0", "0", "+", "0", "+"}, lower.calls());
        var inside = GatkSegmentCaller.call(lengths, log2, .5, 1.5, 1, Math.nextDown(1.5));
        assertEquals("-", inside.calls()[4]);
    }

    @Test void identicalNeutralValuesHaveZeroSdAndMissingMeasurementKeepsUpstreamSymbol() {
        var result = standard(Double.NaN, 0, 0, -1, 1);
        assertEquals(2, result.initialCount());
        assertEquals(2, result.retainedCount());
        assertEquals(1, result.mean());
        assertEquals(0, result.sd());
        assertArrayEquals(new String[]{"0", "0", "0", "-", "+"}, result.calls());
    }

    @Test void noNeutralSupportPreservesUndefinedStatistics() {
        var result = standard(-1, 1);
        assertEquals(0, result.initialCount());
        assertEquals(0, result.retainedCount());
        assertTrue(Double.isNaN(result.initialMean()));
        assertTrue(Double.isNaN(result.initialSd()));
        assertTrue(Double.isNaN(result.mean()));
        assertTrue(Double.isNaN(result.sd()));
        assertArrayEquals(new String[]{"0", "0"}, result.calls());
    }

    @Test void aSingleInitialNeutralSegmentDoesNotDefineAnSd() {
        var result = standard(-1, 0, 1);
        assertEquals(1, result.initialCount());
        assertEquals(1, result.initialMean());
        assertTrue(Double.isNaN(result.initialSd()));
        assertEquals(0, result.retainedCount());
        assertTrue(Double.isNaN(result.mean()));
        assertTrue(Double.isNaN(result.sd()));
        assertArrayEquals(new String[]{"0", "0", "0"}, result.calls());
    }

    @Test void emptyAfterOneTrim() {
        var result = GatkSegmentCaller.call(new int[]{3, 3, 3}, new double[]{-1, 0, 1}, .5, 1, .1, 2);
        assertEquals(2, result.initialCount());
        assertEquals(0, result.retainedCount());
        assertTrue(Double.isNaN(result.sd()));
        assertArrayEquals(new String[]{"0", "0", "0"}, result.calls());
    }

    @Test void singleRemainingObservationHasMeanButNoSd() {
        var result = GatkSegmentCaller.call(new int[]{2, 2, 2, 2}, new double[]{-1, 0, 1, 2}, .5, 2, .5, 2);
        assertEquals(3, result.initialCount());
        assertEquals(1, result.retainedCount());
        assertEquals(1, result.mean());
        assertTrue(Double.isNaN(result.sd()));
        assertArrayEquals(new String[]{"0", "0", "0", "0"}, result.calls());
    }

    @Test void rejectInvalidInputDimensionsAndMeasurements() {
        int[] lengths = {1};
        double[] ratios = {0};
        assertThrows(IllegalArgumentException.class, () -> GatkSegmentCaller.call(null, ratios, 0, 1, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> GatkSegmentCaller.call(lengths, null, 0, 1, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> GatkSegmentCaller.call(lengths, new double[2], 0, 1, 1, 1));
        for (int size : new int[]{0, -1})
            assertThrows(IllegalArgumentException.class, () -> GatkSegmentCaller.call(new int[]{size}, ratios, 0, 1, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> standard(Double.NEGATIVE_INFINITY));
        assertThrows(IllegalArgumentException.class, () -> standard(Double.POSITIVE_INFINITY));
    }

    @ParameterizedTest @ValueSource(doubles = {0, -1, Double.NaN, Double.POSITIVE_INFINITY})
    void rejectInvalidUpperOrZ(double bad) {
        int[] lengths = {1};
        double[] ratios = {0};
        assertThrows(IllegalArgumentException.class, () -> GatkSegmentCaller.call(lengths, ratios, .5, bad, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> GatkSegmentCaller.call(lengths, ratios, .5, 1, bad, 1));
        assertThrows(IllegalArgumentException.class, () -> GatkSegmentCaller.call(lengths, ratios, .5, 1, 1, bad));
    }

    @ParameterizedTest @ValueSource(doubles = {-1, 1, 2, Double.NaN, Double.NEGATIVE_INFINITY})
    void rejectInvalidLowerBound(double bad) {
        assertThrows(IllegalArgumentException.class,
                () -> GatkSegmentCaller.call(new int[]{1}, new double[]{0}, bad, 1, 1, 1));
    }
}
