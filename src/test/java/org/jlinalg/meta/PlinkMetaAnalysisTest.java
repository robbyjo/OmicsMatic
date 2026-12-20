/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.meta;

import java.util.concurrent.CancellationException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkMetaAnalysisTest {
    @Test void unequalPrecisionCanReverseEffectDirectionAfterRandomWeighting() {
        // Weights 1 and 1/4 give fixed variance 4/5, Q=64/5, C=2/5.
        // Random variance = 30.5 * 33.5 / 64. P references use erfc(|Z|/sqrt(2)).
        var r = PlinkMetaAnalysis.combine(new double[]{-3, 5}, new double[]{1, 2});
        assertEquals(2, r.studies());
        assertEquals(-1.4, r.fixedBeta(), 1e-15);
        assertEquals(Math.sqrt(.8), r.fixedSe(), 1e-15);
        assertEquals(-1.5652475842498528, r.fixedZ(), 1e-14);
        assertEquals(.11752486809663919, r.fixedP(), 1e-14);
        assertEquals(12.8, r.q(), 1e-14);
        assertEquals(.0003466193511346677, r.qP(), 1e-16);
        assertEquals(92.1875, r.iSquaredPct(), 1e-13);
        assertEquals(29.5, r.tau2(), 1e-13);
        assertEquals(.8125, r.randomBeta(), 1e-14);
        assertEquals(3.9956030521061523, r.randomSe(), 1e-14);
        assertEquals(.20334852822071928, r.randomZ(), 1e-14);
        assertEquals(.8388626277493322, r.randomP(), 1e-14);
    }

    @Test void reportAllSingletonRepeatsInputWithNoHeterogeneityEstimate() {
        var r = PlinkMetaAnalysis.combine(new double[]{-.5}, new double[]{.25});
        assertEquals(1, r.studies());
        assertEquals(-.5, r.fixedBeta());
        assertEquals(.25, r.fixedSe());
        assertEquals(-2, r.fixedZ());
        assertEquals(.04550026389635843, r.fixedP(), 1e-15);
        assertEquals(r.fixedBeta(), r.randomBeta());
        assertEquals(r.fixedSe(), r.randomSe());
        assertEquals(r.fixedZ(), r.randomZ());
        assertEquals(r.fixedP(), r.randomP());
        assertTrue(Double.isNaN(r.q()));
        assertTrue(Double.isNaN(r.qP()));
        assertTrue(Double.isNaN(r.iSquaredPct()));
        assertTrue(Double.isNaN(r.tau2()));
    }

    @Test void zeroHeterogeneityWithUnequalPrecisions() {
        var r = PlinkMetaAnalysis.combine(new double[]{0, 0, 0}, new double[]{1, 2, 4});
        assertEquals(0, r.q());
        assertEquals(1, r.qP());
        assertEquals(0, r.tau2());
        assertEquals(0, r.iSquaredPct());
        assertEquals(Math.sqrt(16.0 / 21), r.fixedSe());
        assertEquals(r.fixedSe(), r.randomSe());
        assertEquals(1, r.fixedP());
        assertEquals(1, r.randomP());
    }

    @Test void qExactlyAtDegreesOfFreedomKeepsZeroVariance() {
        var r = PlinkMetaAnalysis.combine(new double[]{-1, 0, 1}, new double[]{1, 1, 1});
        assertEquals(2, r.q());
        assertEquals(Math.exp(-1), r.qP(), 1e-15);
        assertEquals(0, r.iSquaredPct());
        assertEquals(0, r.tau2());
        assertEquals(r.fixedZ(), r.randomZ());
        assertEquals(r.fixedSe(), r.randomSe());
    }

    @Test void noStudyDirectionIsInferredAndTheInputsAreNotModified() {
        double[] beta = {-.75, 1.5, -.25, 2};
        double[] se = {.25, .5, .125, .25};
        var r = PlinkMetaAnalysis.combine(beta, se);
        var reversed = PlinkMetaAnalysis.combine(new double[]{.75, -1.5, .25, -2}, se);
        assertEquals(-r.fixedBeta(), reversed.fixedBeta());
        assertEquals(-r.randomBeta(), reversed.randomBeta());
        assertEquals(r.q(), reversed.q());
        assertEquals(r.tau2(), reversed.tau2());
        assertEquals(r.fixedP(), reversed.fixedP());
        assertEquals(r.randomP(), reversed.randomP());
        assertArrayEquals(new double[]{-.75, 1.5, -.25, 2}, beta);
        assertArrayEquals(new double[]{.25, .5, .125, .25}, se);
    }

    @Test void largeCommonOffsetStillResolvesHeterogeneity() {
        var r = PlinkMetaAnalysis.combine(new double[]{1e10 - 1, 1e10 + 1}, new double[]{1, 1});
        assertEquals(2, r.q());
        assertEquals(1, r.tau2());
        assertEquals(.1572992070502851, r.qP(), 1e-14);
        assertEquals(50, r.iSquaredPct());
    }

    @Test void smallUpperTailDoesNotCancelAgainstOne() {
        var r = PlinkMetaAnalysis.combine(new double[]{-10}, new double[]{1});
        assertEquals(1.523970604832119e-23, r.fixedP(), 1e-35);
        assertEquals(r.fixedP(), r.randomP());
    }

    @Test void participatingStudiesRequireCompleteFiniteEffectsAndPositiveSe() {
        double[] one = {1};
        assertThrows(IllegalArgumentException.class, () -> PlinkMetaAnalysis.combine(null, one));
        assertThrows(IllegalArgumentException.class, () -> PlinkMetaAnalysis.combine(one, null));
        assertThrows(IllegalArgumentException.class, () -> PlinkMetaAnalysis.combine(new double[0], new double[0]));
        assertThrows(IllegalArgumentException.class, () -> PlinkMetaAnalysis.combine(one, new double[2]));
        for (double invalid : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
            assertThrows(IllegalArgumentException.class, () -> PlinkMetaAnalysis.combine(new double[]{invalid}, one));
            assertThrows(IllegalArgumentException.class, () -> PlinkMetaAnalysis.combine(one, new double[]{invalid}));
        }
        for (double invalid : new double[]{0, -1})
            assertThrows(IllegalArgumentException.class, () -> PlinkMetaAnalysis.combine(
                    new double[]{1, 2}, new double[]{1, invalid}));
    }

    @Test void cannotEstimateWithUnresolvedWeightsOrVarianceDenominator() {
        for (double extreme : new double[]{1e-200, 1e200, 1e-90, 1e90, 1e12})
            assertThrows(ArithmeticException.class, () -> PlinkMetaAnalysis.combine(
                    new double[]{-1, 1}, new double[]{1, extreme}));
        assertThrows(ArithmeticException.class, () -> PlinkMetaAnalysis.combine(
                new double[]{Double.MAX_VALUE}, new double[]{Double.MIN_VALUE}));
    }

    @Test void interruptedThreadDoesNotProduceAResult() {
        Thread.currentThread().interrupt();
        try {
            assertThrows(CancellationException.class,
                    () -> PlinkMetaAnalysis.combine(new double[]{1, 2}, new double[]{1, 1}));
            assertTrue(Thread.currentThread().isInterrupted());
        } finally {
            Thread.interrupted();
        }
    }
}
