/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class PrsDcmMetricsTest {
    private static final double EPS = 1e-13;

    @Test void tiedPlacementAndThresholdCalculationsAgreeWithPairwiseCounts() throws IOException {
        double[] y = {1,1,1,1,1,1,0,0,0,0,0,0};
        double[] score = {1,2,2,3,4,6,1,1,2,3,5,6};
        var result = PrsDcmMetrics.compute(y, score);
        // Case placements in twelfths 2,5,5,7,8,11. Control placements 11,11,8,5,2,1.
        assertEquals(19.0 / 36, result.auc(), EPS);
        assertEquals(0.17159946299993367, result.low(), EPS);
        assertEquals(0.8839560925556219, result.high(), EPS);
        // At the six descending thresholds, (TP,FP) = (1,1),(1,2),(2,2),(3,3),(5,4),(6,6).
        assertEquals(13.0 / 24, result.prArea(), EPS);
        assertEquals(14.0 / 27, result.averagePrecision(), EPS);
        assertArrayEquals(new double[]{1,2,2,3,4,6,1,1,2,3,5,6}, score);
        assertArrayEquals(new double[]{1,1,1,1,1,1,0,0,0,0,0,0}, y);
    }

    @Test void reversedScoresKeepTheirDirectionAndControlOnlySteps() throws IOException {
        double[] y = {1,1,0,0};
        assertEquals(new PrsDcmMetrics.Result(1, 1, 1, 1, 1),
                PrsDcmMetrics.compute(y, new double[]{4,3,2,1}));
        var reversed = PrsDcmMetrics.compute(y, new double[]{1,2,3,4});
        assertEquals(0, reversed.auc(), EPS);
        assertEquals(0, reversed.low(), EPS);
        assertEquals(0, reversed.high(), EPS);
        assertEquals(7.0 / 24, reversed.prArea(), EPS);
        assertEquals(5.0 / 12, reversed.averagePrecision(), EPS);
    }

    @Test void tiedSignedZerosAreOneThresholdAndIntervalsClipAtBothBoundaries() throws IOException {
        double[] y = {1,1,0,0};
        var forward = PrsDcmMetrics.compute(y, new double[]{+0.0,1,-0.0,-1});
        var reverse = PrsDcmMetrics.compute(y, new double[]{-0.0,-1,+0.0,1});
        assertEquals(0.875, forward.auc(), EPS);
        assertEquals(0.5285240439125805, forward.low(), EPS);
        assertEquals(1, forward.high(), EPS);
        assertEquals(0.125, reverse.auc(), EPS);
        assertEquals(0, reverse.low(), EPS);
        assertEquals(1 - forward.low(), reverse.high(), EPS);
        assertEquals(11.0 / 12, forward.prArea(), EPS);
        assertEquals(5.0 / 6, forward.averagePrecision(), EPS);
    }

    @Test void constantScoresAtCohortScaleUseLongPairCounts() throws IOException {
        double[] y = new double[200_000];
        Arrays.fill(y, 0, 50_000, 1);
        var result = PrsDcmMetrics.compute(y, new double[y.length]);
        assertEquals(new PrsDcmMetrics.Result(0.5, 0.5, 0.5, 0.625, 0.25), result);
    }

    @Test void invalidLabelsNonfiniteValuesAndInsufficientClassCountsFail() {
        double[] y = {0,0,1,1};
        double[] s = {1,2,3,4};
        assertThrows(IOException.class, () -> PrsDcmMetrics.compute(y, new double[3]));
        assertThrows(IOException.class, () -> PrsDcmMetrics.compute(new double[]{0,0,0,1}, s));
        assertThrows(IOException.class, () -> PrsDcmMetrics.compute(new double[]{1,0,1,1}, s));
        assertThrows(IOException.class, () -> PrsDcmMetrics.compute(new double[]{0,1,2,0}, s));
        for (double x : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
            assertThrows(IOException.class, () -> PrsDcmMetrics.compute(new double[]{0,1,x,0}, s));
            assertThrows(IOException.class, () -> PrsDcmMetrics.compute(y, new double[]{0,1,2,x}));
        }
    }
}
