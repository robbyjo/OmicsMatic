/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.xwas;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class LdscSegRegressionTest {
    private final double[] z = {1, 2, 3, 2, 2, 3, -2, 2, 3, -3, 2, 3};
    private final double[] n = new double[z.length], wld = new double[z.length];
    private final double[] counts = {100, 200, 300};
    private final double[][] scores = new double[z.length][counts.length];

    LdscSegRegressionTest() {
        Arrays.fill(n, 100);
        Arrays.fill(wld, 1);
        for (int i = 0; i < scores.length; i++) scores[i][i % 3] = 1;
    }

    private LdscSegRegression.Fit fit(int blocks, Double cutoff) {
        return LdscSegRegression.fit("target", z, n, wld, scores, counts, blocks, 1.0, cutoff);
    }

    @Test void targetCoefficientUsesItsOwnJackknifeAndUpperTail() {
        // Equal weights and one row per annotation per block. The target responses
        // after subtracting the intercept are 0, 3, 3, 8 with mean 3.5 and SEM sqrt(2.75).
        var result = fit(4, null);
        assertEquals(12, result.retained());
        assertEquals(4, result.blocks());
        assertEquals(80, result.cutoff());
        assertArrayEquals(new double[]{0.035, 0.03, 0.08, 1}, result.regression().estimates(), 1e-14);
        var test = result.test();
        assertEquals("target", test.name());
        assertEquals(0.035, test.coefficient(), 1e-14);
        assertEquals(Math.sqrt(2.75) / 100, test.se(), 1e-14);
        assertEquals(2.1105794120443453, test.z(), 1e-13);
        assertEquals(0.017404239405933577, test.p(), 1e-14);
    }

    @Test void upperTailRetainsSignAndSmallProbabilities() {
        assertEquals(0.5, LdscSegRegression.test("zero", 0, 1).p());
        assertEquals(0.9986501019683699, LdscSegRegression.test("negative", -6, 2).p(), 1e-15);
        assertEquals(1.1285884059538405e-19, LdscSegRegression.test("positive", 9, 1).p(), 1e-32);
    }

    @Test void prefilterMaximumSetsStrictCutoffAndRetainedRowsStayInOrder() {
        for (int i = 0; i < z.length; i++) {
            n[i] += i;
            wld[i] += i * 0.2;
            scores[i][2] -= i * 0.01;
        }
        n[1] = 100_000;
        z[1] = -10; // Exactly 100 is excluded, even though this row sets the cutoff.
        z[5] = 11;
        z[7] = 9;   // 81 remains because the prefilter cutoff is 100.
        int[] keep = {0, 2, 3, 4, 6, 7, 8, 9, 10, 11};
        var expected = StratifiedLdsc.fit(
                Arrays.stream(keep).mapToDouble(i -> z[i] * z[i]).toArray(),
                Arrays.stream(keep).mapToObj(i -> scores[i]).toArray(double[][]::new),
                Arrays.stream(keep).mapToDouble(i -> wld[i]).toArray(),
                Arrays.stream(keep).mapToDouble(i -> n[i]).toArray(), counts, 4, null);
        var result = LdscSegRegression.fit("T", z, n, wld, scores, counts, 4, null, null);
        assertEquals(100, result.cutoff());
        assertEquals(keep.length, result.retained());
        assertArrayEquals(expected.estimates(), result.regression().estimates());
        assertArrayEquals(expected.weights(), result.regression().weights());
        assertArrayEquals(expected.separators(), result.regression().separators());
        for (int block = 0; block < 4; block++)
            assertArrayEquals(expected.deleteValues()[block], result.regression().deleteValues()[block]);
        assertEquals(9, fit(4, 81.0).retained());
    }

    @Test void blockCountIsCappedBeforeFilteringAndNeverRecappedAfterward() {
        assertEquals(12, fit(200, null).blocks());
        z[0] = 10;
        assertThrows(IllegalArgumentException.class, () -> fit(200, 100.0));
        assertThrows(IllegalArgumentException.class, () -> fit(1, null));
        assertThrows(IllegalArgumentException.class, () -> fit(4, 1.0));
    }

    @Test void filteringCannotHideMalformedRows() {
        z[0] = 10;
        wld[0] = Double.NaN;
        assertThrows(IllegalArgumentException.class, () -> fit(4, null));
        wld[0] = 1;
        n[0] = 0;
        assertThrows(IllegalArgumentException.class, () -> fit(4, null));
        n[0] = 100;
        scores[0][1] = Double.POSITIVE_INFINITY;
        assertThrows(IllegalArgumentException.class, () -> fit(4, null));
        scores[0] = new double[2];
        assertThrows(IllegalArgumentException.class, () -> fit(4, null));
        scores[0] = new double[3];
        z[0] = Double.MAX_VALUE;
        assertThrows(IllegalArgumentException.class, () -> fit(4, null));
    }

    @Test void invalidInputAndUndefinedTestsAreRefused() {
        assertThrows(IllegalArgumentException.class, () -> LdscSegRegression.test(" ", 1, 1));
        assertThrows(IllegalArgumentException.class, () -> LdscSegRegression.test("T", Double.NaN, 1));
        assertThrows(IllegalArgumentException.class, () -> LdscSegRegression.test("T", 1, 0));
        assertThrows(IllegalArgumentException.class, () -> LdscSegRegression.test("T", 1, Double.MIN_VALUE));
        assertThrows(IllegalArgumentException.class, () -> fit(4, Double.NaN));
        assertThrows(IllegalArgumentException.class, () -> fit(4, 0.0));
        assertThrows(IllegalArgumentException.class, () ->
                LdscSegRegression.fit("T", z, n, wld, scores, counts, 4, Double.NEGATIVE_INFINITY, null));
        for (int i = 0; i < z.length; i += 3) z[i] = 1;
        var failure = assertThrows(IllegalArgumentException.class, () -> fit(4, null));
        assertTrue(failure.getMessage().contains("standard error"));
    }

    @Test void oversizedDesignFailsBeforeReadingOrCopyingScoreRows() {
        int rows = 32_000;
        var failure = assertThrows(IllegalArgumentException.class, () -> LdscSegRegression.fit(
                "T", new double[rows], new double[rows], new double[rows], new double[rows][],
                new double[256], 4, null, null));
        assertTrue(failure.getMessage().contains("capacity"));
    }
}
