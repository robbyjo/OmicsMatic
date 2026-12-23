/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class ExpressionLeverageTest {
    private static final double EPS = 2e-14;

    @Test void addsInterceptAndLeavesSamplesUnchanged() {
        double[][] design = {{0}, {1}, {2}, {3}};
        double[] expected = {.7, .3, .3, .7};
        assertArrayEquals(expected, ExpressionLeverage.hat(design), EPS);
        for (int i = 0; i < design.length; i++) assertArrayEquals(new double[]{i}, design[i]);
        assertArrayEquals(expected, ExpressionLeverage.hat(new double[][] {
                {1, 0}, {1, 1}, {1, 2}, {1, 3}}), EPS);
    }

    @Test void interceptAloneIncludesZeroAndConstantPredictors() {
        double[] expected = {.25, .25, .25, .25};
        assertArrayEquals(expected, ExpressionLeverage.hat(new double[4][0]), EPS);
        assertArrayEquals(expected, ExpressionLeverage.hat(new double[][] {
                {0, 7}, {0, 7}, {0, 7}, {0, 7}}), EPS);
    }

    @Test void redundantAndZeroColumnsDoNotHideLaterIndependentGroups() {
        double[][] design = {
                {1, 1, 0, 2, 0, 0}, {1, 1, 0, 2, 0, 0},
                {1, 0, 0, 0, 1, 0}, {1, 0, 0, 0, 1, 0}, {1, 0, 0, 0, 1, 0},
                {1, 0, 0, 0, 0, 1}};
        assertArrayEquals(new double[]{.5, .5, 1./3, 1./3, 1./3, 1},
                ExpressionLeverage.hat(design), EPS);
    }

    @Test void rankThresholdIsRelativeToEachOriginalColumn() {
        // Two orthogonal contrasts added to the intercept. The second predictor
        // is an almost exact copy of the first with a small orthogonal component.
        for (double scale : new double[]{1e-220, 1, 1e220}) {
            for (double delta : new double[]{5e-8, 2e-7}) {
                double[][] design = new double[4][2];
                for (int i = 0; i < 4; i++) {
                    design[i][0] = i < 2 ? 1 : -1;
                    design[i][1] = scale * (design[i][0] + (i % 2 == 0 ? delta : -delta));
                }
                double expected = delta < 1e-7 ? .5 : .75;
                for (double value : ExpressionLeverage.hat(design)) assertEquals(expected, value, 5e-9);
            }
        }
    }

    @Test void extremeFiniteColumnsPreserveGroupProjection() {
        for (double scale : new double[]{Double.MIN_VALUE, Double.MAX_VALUE}) {
            assertArrayEquals(new double[]{.5, .5, .5, .5},
                    ExpressionLeverage.hat(new double[][]{{scale}, {scale}, {-scale}, {-scale}}), EPS);
        }
    }

    @Test void saturatedDesignsAndSingleSampleHaveUnitLeverage() {
        assertArrayEquals(new double[]{1}, ExpressionLeverage.hat(new double[][]{{0, 1}}), EPS);
        assertArrayEquals(new double[]{1, 1, 1}, ExpressionLeverage.hat(new double[][] {
                {0, 0, 2, 1}, {1, 0, 2, 1}, {0, 1, 2, 1}}), EPS);
    }

    @Test void validatesAllEntriesEvenAfterSaturation() {
        for (double[][] invalid : new double[][][]{null, {}, {null}, {{1}, null}, {{0}, {1, 2}},
                {{Double.NaN}}, {{1, Double.NEGATIVE_INFINITY}}, {{0, 1}, {1, Double.POSITIVE_INFINITY}}})
            assertThrows(IllegalArgumentException.class, () -> ExpressionLeverage.hat(invalid));
    }
}
