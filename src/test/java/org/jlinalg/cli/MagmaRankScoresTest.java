/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class MagmaRankScoresTest {
    @Test void inputProbabilitiesRemainUnroundedAndUnfloored() throws IOException {
        for (double p : new double[]{0, Double.MIN_VALUE, 1e-130, 0.025, 0.5, Math.nextDown(1.0), 1})
            assertEquals(p, MagmaRankScores.probability(p, true));
    }

    @Test void zScoresUseTheUpperTailEvenBeyondCdfRounding() throws IOException {
        assertEquals(0.5, MagmaRankScores.probability(0, false), 1e-15);
        assertEquals(0.9772498680518208, MagmaRankScores.probability(-2, false), 1e-15);
        assertEquals(0.02275013194817921, MagmaRankScores.probability(2, false), 1e-15);
        assertEquals(7.619853024160526e-24, MagmaRankScores.probability(10, false), 1e-36);
    }

    @Test void rawAndUniformWeightsPreserveTheirDistinctInputContracts() throws IOException {
        for (double z : new double[]{-3.1256789, 0, 1.23456789e-7, 12.3456789012345}) {
            assertEquals(Double.toString(z), MagmaRankScores.weight(z, false, "raw"));
            assertEquals("1", MagmaRankScores.weight(z, false, "uniform"));
        }
        assertEquals("1", MagmaRankScores.weight(1, true, "uniform"));
        assertThrows(IOException.class, () -> MagmaRankScores.weight(0.05, true, "raw"));
    }

    @Test void scdrsUsesOneSidedQuantilesAndFiveSignificantDigits() throws IOException {
        assertEquals("1.6449", MagmaRankScores.weight(0.05, true, "scdrs"));
        assertEquals("-1.6449", MagmaRankScores.weight(0.95, true, "scdrs"));
        assertEquals("-2.3457", MagmaRankScores.weight(-2.3456789, false, "scdrs"));
        assertEquals("1.2346e-05", MagmaRankScores.weight(0.000012345678, false, "scdrs"));
        assertEquals("2.5", MagmaRankScores.weight(2.5, false, "scdrs"));
    }

    @Test void scdrsCapsUpperWeightsButRejectsNonfiniteLowerWeights() throws IOException {
        for (double p : new double[]{0, 1e-200, 1e-100, 1e-30})
            assertEquals("10", MagmaRankScores.weight(p, true, "scdrs"));
        assertEquals("10", MagmaRankScores.weight(12.5, false, "scdrs"));
        assertThrows(IOException.class, () -> MagmaRankScores.weight(1, true, "scdrs"));
    }

    @Test void bhUsesTheLargestPassingRankAndKeepsEarlierMisses() {
        // The first P misses 0.01, then ranks two and three pass 0.02 and 0.03.
        double[] p = {0.013, 0.018, 0.029, 0.049, 0.3};
        assertEquals(3, MagmaRankScores.count(p, 1, 5, 0.05, null));
        assertEquals(2, MagmaRankScores.count(p, 1, 2, 0.05, null));
        assertEquals(4, MagmaRankScores.count(p, 4, 5, 0.05, null));
    }

    @Test void multipleTestingIncludesExactBoundariesAcrossTheFullFamily() {
        // FWER threshold is 0.125 / 4, even with the output capped at two.
        double[] p = {0.03125, Math.nextUp(0.03125), 0.09375, 0.9};
        assertEquals(1, MagmaRankScores.count(p, 0, 2, null, 0.125));
        assertEquals(3, MagmaRankScores.count(p, 0, 4, 0.125, null));
        p[2] = Math.nextUp(p[2]);
        assertEquals(2, MagmaRankScores.count(p, 0, 4, 0.125, null));
    }

    @Test void requestedBoundsRespectAvailableGenesAndLowerTheMinimumToTheCap() {
        double[] p = {0.2, 0.3, 0.6, 0.8};
        assertEquals(3, MagmaRankScores.count(p, 1, 3, null, null));
        assertEquals(4, MagmaRankScores.count(p, 100, 1000, null, null));
        assertEquals(4, MagmaRankScores.count(p, 100, 1000, 0.01, null));
        assertEquals(2, MagmaRankScores.count(p, 100, 2, null, 0.01));
        assertEquals(0, MagmaRankScores.count(p, 0, 4, 0.01, null));
        assertEquals(0, MagmaRankScores.count(new double[0], 100, 1000, null, null));
    }
}
