package org.jlinalg.genetics;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.genetics.MungeSumstatsMath.*;

class MungeSumstatsMathTest {
    @Test void sampleSizeFactorsAndRIntegerTruncationRemainDistinct() {
        double[] ca = {100, 31, 55.2}, co = {100, 107, 82.1};
        assertArrayEquals(new int[]{200, 138, 137}, sampleSizes(ca, co, SampleSize.SUM));
        assertArrayEquals(new int[]{100, 48, 66}, sampleSizes(ca, co, SampleSize.GIANT));
        assertArrayEquals(new int[]{200, 96, 132}, sampleSizes(ca, co, SampleSize.METAL));
        assertArrayEquals(new int[]{200, 62, 110}, sampleSizes(ca, co, SampleSize.LDSC));
    }
    @Test void ldscUsesAllMaximumTiesAndWholePopulation() {
        double[] ca = {100, 200, 50}, co = {300, 200, 150};
        assertArrayEquals(new int[]{266, 533, 133}, sampleSizes(ca, co, SampleSize.LDSC));
        assertArrayEquals(new double[]{100, 200, 50}, ca);
        assertArrayEquals(new double[]{300, 200, 150}, co);
    }
    @Test void inverseChiSquareKeepsEffectSignAndEndpoints() {
        double p = 0.04550026389635842;
        assertEquals(2, zFromP(0.1, p), 2e-14);
        assertEquals(-2, zFromP(-0.1, p), 2e-14);
        assertEquals(0, zFromP(0, p));
        assertEquals(0, zFromP(1, 1));
        assertEquals(-3, zFromBeta(-0.6, 0.2), 1e-14);
        assertTrue(Double.isFinite(zFromP(1, 1e-300)));
    }
    @Test void zeroPAndInvalidNumericsNeverBecomeFiniteResults() {
        assertThrows(ArithmeticException.class, () -> zFromP(1, 0));
        assertThrows(ArithmeticException.class, () -> zFromP(0, 0));
        assertThrows(IllegalArgumentException.class, () -> zFromP(1, -0.01));
        assertThrows(IllegalArgumentException.class, () -> zFromP(1, 1.01));
        assertThrows(ArithmeticException.class, () -> zFromBeta(Double.NaN, 1));
        assertThrows(IllegalArgumentException.class, () -> zFromBeta(1, 0));
        assertThrows(ArithmeticException.class, () -> zFromBeta(Double.MAX_VALUE, Double.MIN_NORMAL));
    }
    @Test void swapsUseReciprocalOddsButSignedAndFrequencyRules() {
        assertEquals(0.25, flippedEffect(4, Effect.OR));
        assertEquals(0.8, flippedEffect(0.2, Effect.FRQ));
        for (Effect x : new Effect[]{Effect.BETA, Effect.Z, Effect.LOG_ODDS, Effect.SIGNED_SUMSTAT})
            assertEquals(-0.7, flippedEffect(0.7, x));
        // This low-level expression does not pretend to validate frequency or
        // odds-ratio semantics; the full original QC owns that separate check.
        assertEquals(1.2, flippedEffect(-0.2, Effect.FRQ));
        assertThrows(ArithmeticException.class, () -> flippedEffect(0, Effect.OR));
    }
    @Test void invalidSampleColumnsAndOriginalIntegerOverflowAreRefused() {
        assertThrows(IllegalArgumentException.class, () -> sampleSizes(new double[0], new double[0], SampleSize.SUM));
        assertThrows(IllegalArgumentException.class, () -> sampleSizes(new double[]{1}, new double[]{1, 2}, SampleSize.SUM));
        assertArrayEquals(new int[]{1}, sampleSizes(new double[]{0}, new double[]{1}, SampleSize.SUM));
        assertArrayEquals(new int[]{0}, sampleSizes(new double[]{0}, new double[]{1}, SampleSize.GIANT));
        assertThrows(IllegalArgumentException.class, () -> sampleSizes(new double[]{-1}, new double[]{1}, SampleSize.SUM));
        assertThrows(IllegalArgumentException.class, () -> sampleSizes(new double[]{0}, new double[]{1}, SampleSize.LDSC));
        assertThrows(ArithmeticException.class, () -> sampleSizes(new double[]{Double.NaN}, new double[]{1}, SampleSize.SUM));
        assertThrows(ArithmeticException.class, () -> sampleSizes(new double[]{2_000_000_000}, new double[]{2_000_000_000}, SampleSize.SUM));
    }
}
