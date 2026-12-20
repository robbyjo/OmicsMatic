/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.util.Arrays;
import java.util.concurrent.CancellationException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class SeuratModuleScoreTest {
    // R 4.6.1, Mersenne-Twister/Inversion/Rejection. After set.seed(1) and
    // rnorm(12), six sample.int(4, 2, FALSE) draws give the 1-based pairs
    // (1,4), (2,1), (1,2), (2,4), (1,3), (1,3).
    private static final int[][] MODULES = {{0, 4, 8}, {3, 7, 11}};

    private static double[][] expression() {
        double[][] matrix = new double[12][2];
        for (int i = 0; i < matrix.length; i++) {
            matrix[i][0] = i + 1;
            matrix[i][1] = 3 * (i + 1);
        }
        return matrix;
    }

    @Test void rSeededDrawOrderAndPerCellDifferences() {
        var result = SeuratModuleScore.score(expression(), MODULES, 3, 2, 1);
        assertArrayEquals(new int[]{1,1,1,1,2,2,2,2,3,3,3,3}, result.bins());
        assertArrayEquals(new int[]{0,3,5,4,8,9}, result.controls()[0]);
        assertArrayEquals(new int[]{1,3,4,6,8,10}, result.controls()[1]);
        assertArrayEquals(new double[]{-5.0 / 6, -2.5}, result.scores()[0], 1e-14);
        assertArrayEquals(new double[]{5.0 / 3, 5}, result.scores()[1], 1e-14);
    }

    @Test void zeroMeansAreBinnedByRNormalsAndSampledInStableOriginalOrder() {
        // The four smallest rnorm values are at zero-based indices 2,5,0,9.
        // Their sampling pool must be 0,2,5,9, not their jittered rank order.
        var result = SeuratModuleScore.score(new double[12][3], new int[][]{{0,4,3},{5,1,8}}, 3, 2, 1);
        assertArrayEquals(new int[]{1,2,1,3,2,1,2,3,3,1,3,2}, result.bins());
        assertArrayEquals(new int[]{0,9,4,1,3,7}, result.controls()[0]);
        assertArrayEquals(new int[]{2,9,1,6,3,8}, result.controls()[1]);
        for (double[] row : result.scores()) assertArrayEquals(new double[3], row);
    }

    @Test void nonmonotonePoolMapsBinsAndDrawsBackToInputGenes() {
        double[] means = {12,1,11,2,10,3,9,4,8,5,7,6};
        var plan = SeuratModuleScore.plan(means, new int[][]{{1,9,6}}, 3, 2, 1);
        assertArrayEquals(new int[]{3,1,3,1,3,1,3,1,2,2,2,2}, plan.bins());
        assertArrayEquals(new int[]{1,7,11,9,6,4}, plan.controls()[0]);
        assertArrayEquals(new double[]{12,1,11,2,10,3,9,4,8,5,7,6}, means);
    }

    @Test void quantileBoundaryTiesUseUpperBinAndIncludeTheMaximum() {
        var plan = SeuratModuleScore.plan(new double[]{1,2,3,3,4,5},
                new int[][]{{0,2}}, 2, 2, 3);
        assertArrayEquals(new int[]{1,1,2,2,2,2}, plan.bins());
        assertEquals(4, plan.controls()[0].length);
        assertTrue(plan.controls()[0][0] < 2);
        assertTrue(plan.controls()[0][1] < 2);
        assertTrue(plan.controls()[0][2] >= 2);
        assertTrue(plan.controls()[0][3] >= 2);
    }

    @Test void repeatedTargetsDoNotConsumeDrawsAndControlsAreUniquePerModule() {
        var result = SeuratModuleScore.score(expression(), new int[][]{{0,1,0,2,2},{3,7,11}}, 3, 2, 1);
        assertArrayEquals(new int[]{0,3,1}, result.controls()[0]);
        assertArrayEquals(new int[]{1,3,4,6,8,10}, result.controls()[1]);
        assertArrayEquals(new double[]{-1.0 / 3, -1}, result.scores()[0], 1e-14);
    }

    @Test void planAndScoreAgreeAcrossSeedsAndExposeOnlyCopies() {
        double[][] matrix = expression();
        double[] means = Arrays.stream(matrix).mapToDouble(row -> (row[0] + row[1]) / 2).toArray();
        for (int seed : new int[]{-7, 0, 1, Integer.MAX_VALUE}) {
            var plan = SeuratModuleScore.plan(means, MODULES, 3, 2, seed);
            var result = SeuratModuleScore.score(matrix, MODULES, 3, 2, seed);
            plan.bins()[0] = -1;
            result.bins()[1] = -1;
            plan.controls()[0][0] = -1;
            result.controls()[1][0] = -1;
            result.scores()[0][1] = Double.NaN;
            assertArrayEquals(plan.bins(), result.bins());
            for (int m = 0; m < MODULES.length; m++)
                assertArrayEquals(plan.controls()[m], result.controls()[m]);
            assertTrue(Double.isFinite(result.scores()[0][1]));
        }
    }

    @Test void rejectsDuplicateBreaksSmallPoolsAndSingleControlDimensionLoss() {
        int[][] one = {{0}};
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.plan(new double[]{1,1,1,1}, one, 2, 2, 1));
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.plan(new double[]{1,2,3,4}, one, 2, 3, 1));
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.plan(new double[]{1,2,3,4}, one, 4, 1, 1));
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.plan(new double[]{1,2,3,4}, one, 1, 1, 1));
    }

    @Test void requiresCompleteRectangularFiniteInputs() {
        int[][] one = {{0}};
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.score(new double[][]{{1},{2}}, one, 1, 2, 1));
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.score(new double[][]{{1,2},{2}}, one, 1, 2, 1));
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.score(new double[][]{{1,2},{2,Double.NaN}}, one, 1, 2, 1));
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.plan(new double[]{1,2,Double.POSITIVE_INFINITY}, one, 1, 2, 1));
        for (int[][] invalid : new int[][][]{null, {}, {null}, {{}}, {{-1}}, {{0,12}}})
            assertThrows(IllegalArgumentException.class,
                    () -> SeuratModuleScore.score(expression(), invalid, 3, 2, 1));
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.score(expression(), one, 0, 2, 1));
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.score(expression(), one, 3, 0, 1));
        assertThrows(IllegalArgumentException.class, () ->
                SeuratModuleScore.score(expression(), one, 3, 2, Integer.MIN_VALUE));
    }

    @Test void interruptedCallerDoesNotReceivePartialControls() {
        Thread.currentThread().interrupt();
        try {
            assertThrows(CancellationException.class, () ->
                    SeuratModuleScore.plan(new double[12], MODULES, 3, 2, 1));
        } finally {
            Thread.interrupted();
        }
    }
}
