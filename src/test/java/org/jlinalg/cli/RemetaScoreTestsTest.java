/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class RemetaScoreTestsTest {
    private static final double[] UNIT = {1, 1};
    private static final double[][] IDENTITY = {{1, 0}, {0, 1}};
    private static final double TAIL1 = .3173105078629141;
    private static final double TAIL2 = .04550026389635842;

    @Test void weightedSumUsesBothCovarianceCrossTerms() {
        var result = RemetaScoreTests.wst(new double[]{-2, -1}, new double[][]{{4, 1}, {1, 9}},
                new double[]{2, .5});
        assertEquals(-4.5, result.score());
        assertEquals(20.25, result.variance());
        assertEquals(1, result.chisq());
        assertEquals(-Math.log10(TAIL1), result.logP(), 1e-14);
        assertEquals(0, RemetaScoreTests.wst(new double[]{1, -1}, IDENTITY, UNIT).logP());
    }

    @Test void acatvUsesSuppliedCauchyWeightsAndMarginalVariancesOnly() {
        double p = Math.tan(Math.PI*(.5-TAIL1)) * .25 + Math.tan(Math.PI*(.5-TAIL2)) * .75;
        double expected = -Math.log10(.5 - Math.atan(p)/Math.PI);
        double[] score = {2, -6}, weights = {1, 3};
        assertEquals(expected, RemetaScoreTests.acatv(score, new double[]{4, 9}, weights), 1e-13);
        assertEquals(expected, RemetaScoreTests.acatv(score, new double[][]{{4, -5}, {-5, 9}}, weights), 1e-13);
    }

    @Test void acatvCapsEvenAnIsolatedNullScoreAndSkipsInactiveSites() {
        assertEquals(-Math.log10(.99), RemetaScoreTests.acatv(new double[]{0}, new double[]{3},
                new double[]{1}), 1e-15);
        assertEquals(-Math.log10(.99), RemetaScoreTests.acatv(new double[]{0, 0}, UNIT, UNIT), 1e-14);
        assertEquals(-Math.log10(TAIL2), RemetaScoreTests.acatv(new double[]{2, 30, 60},
                new double[]{1, 0, 1}, new double[]{1, 1, 0}), 1e-14);
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.acatv(UNIT,
                new double[]{0, 1}, new double[]{1, 0}));
    }

    @Test void singleVariantStillRunsEveryRho() {
        var one = RemetaScoreTests.skato(new double[]{2}, new double[][]{{4}}, new double[]{3});
        assertEquals(-Math.log10(TAIL1), one.logP(), 1e-13);
        assertEquals(8, one.grid().size());
        for (var r : one.grid()) {
            assertEquals(1, r.rank());
            assertEquals(36, r.q(), 1e-13);
            assertEquals(-Math.log10(TAIL1), r.logP(), 1e-13);
        }
        var zero = RemetaScoreTests.skato(new double[]{0}, new double[][]{{4}}, new double[]{3});
        assertEquals(-Math.log10(.999), zero.logP(), 1e-14);
        assertEquals(0, zero.grid().get(0).logP());
    }

    @Test void zeroBurdenVarianceStillAllowsRankOneSkato() {
        double[][] c = {{1, -1}, {-1, 1}};
        double[] score = {2, -2};
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.wst(score, c, UNIT));
        var fit = RemetaScoreTests.skato(score, c, UNIT);
        assertEquals(8, fit.grid().size());
        assertEquals(-Math.log10(TAIL2), fit.logP(), 1e-12);
        var last = fit.grid().get(7);
        assertEquals(1, last.rho());
        assertEquals(.999, last.effectiveRho());
        assertEquals(.008, last.q(), 1e-14);
        assertEquals(1, last.rank());
        assertEquals(-Math.log10(TAIL2), last.logP(), 1e-13);
    }

    @Test void weightedIndependentScoresGiveChiSquareTwoAtRhoZero() {
        // D C D = I, D U = (1, 2). A chi-square(2) has exponential survival.
        var fit = RemetaScoreTests.skato(new double[]{.5, 4}, new double[][]{{.25, 0}, {0, 4}},
                new double[]{2, .5});
        assertEquals(8, fit.grid().size());
        var first = fit.grid().get(0);
        assertEquals(2, first.rank());
        assertEquals(5, first.q());
        assertEquals(2.5 / Math.log(10), first.logP(), 2e-5);
        assertEquals(.5*5 + .5*9, fit.grid().get(6).q());
        assertEquals(8.996, fit.grid().get(7).q(), 1e-14);
    }

    @Test void extremeTailsFollowSeparateSourceBranches() {
        double expected = (800 + Math.log(40) + .5*Math.log(Math.PI/2)) / Math.log(10);
        double[] s = {40}, w = {1};
        double[][] c = {{1}};
        assertEquals(expected, RemetaScoreTests.wst(s, c, w).logP(), 1e-11);
        var fit = RemetaScoreTests.skato(s, c, w);
        assertEquals(expected, fit.logP(), 1e-11);
        assertEquals("CHI1_ASYMPTOTIC", fit.grid().get(0).method());
        // Two-sided normal tail at 40, computed without flooring P.
        assertEquals(349.13597646368186, RemetaScoreTests.acatv(s, w, w), 1e-10);
    }

    @Test void exactCancellationCannotManufactureBurdenSignificance() {
        double r = -Math.sqrt(3)*Math.sqrt(3);
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.wst(UNIT,
                new double[][]{{3,r},{r,3}}, UNIT));
        // A well-resolved small variance is still usable.
        assertEquals(2e-18, RemetaScoreTests.wst(new double[]{1e-9,1e-9},
                new double[][]{{1e-18,0},{0,1e-18}}, UNIT).variance(), 1e-30);
    }

    @Test void invalidInputsDoNotBecomeNullAssociations() {
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.wst(UNIT, IDENTITY, new double[]{1}));
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.wst(UNIT, new double[][]{{1,2},{2,1}}, UNIT));
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.skato(UNIT, new double[][]{{1,1},{0,1}}, UNIT));
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.skato(UNIT, IDENTITY, new double[]{0,0}));
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.acatv(UNIT, UNIT, new double[]{-1,1}));
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.acatv(UNIT, new double[]{Double.NaN,1}, UNIT));
        assertThrows(ArithmeticException.class, () -> RemetaScoreTests.wst(new double[]{1,Double.POSITIVE_INFINITY},
                IDENTITY, UNIT));
    }
}
