/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class HarmonyRidgeTest {
    @Test void unpenalizedInterceptIsRetained() {
        double[][] x = {{2, 99}, {6, 99}};
        double[][] y = HarmonyRidge.correct(x, new double[][]{{1}, {1}},
                new int[][]{{0}, {1}}, new double[]{1, 1});
        // Intercept (4,99), fitted level effects (-1,0) and (1,0).
        assertArrayEquals(new double[]{3, 99}, y[0], 1e-12);
        assertArrayEquals(new double[]{5, 99}, y[1], 1e-12);
        assertArrayEquals(new double[]{2, 99}, x[0]);
        assertArrayEquals(new double[]{6, 99}, x[1]);
    }

    @Test void additiveCovariatesSoftMembershipsAndDifferentPenalties() {
        double[][] x = {{1, 3}, {4, -2}, {2, -1}, {8, 2}};
        double[][] r = {{1, 0}, {.5, .5}, {.25, .75}, {0, 1}};
        int[][] ids = {{0, 2}, {0, 3}, {1, 2}, {1, 3}};
        double[] penalties = {1, 2, 3, 4};
        // Exact rational elimination on [intercept, A0, A1, B0, B1].
        // The two fitted intercepts for PC1 are 231/107 and 478/97.
        double[][] expected = {{697./535, 1153./535}, {1216183./311370, -278689./155685},
                {490897./207580, -58453./51895}, {2122./291, 421./291}};
        double[][] actual = HarmonyRidge.correct(x, r, ids, penalties);
        double[][] reverse = HarmonyRidge.correct(x, r, new int[][]{{2, 0}, {3, 0}, {2, 1}, {3, 1}}, penalties);
        for (int i = 0; i < x.length; i++) {
            assertArrayEquals(expected[i], actual[i], 1e-12);
            assertArrayEquals(expected[i], reverse[i], 1e-12);
        }
    }

    @Test void absentLevelWithinClusterIsValidButEmptyClusterIsSingular() {
        double[][] x = {{5}, {-3}};
        int[][] ids = {{0}, {1}};
        double[] lambda = {1, 1};
        double[][] y = HarmonyRidge.correct(x, new double[][]{{1, 0}, {0, 1}}, ids, lambda);
        for (int i = 0; i < x.length; i++) assertArrayEquals(x[i], y[i], 1e-12);
        var error = assertThrows(IllegalArgumentException.class,
                () -> HarmonyRidge.correct(x, new double[][]{{1, 0}, {1, 0}}, ids, lambda));
        assertTrue(error.getMessage().contains("Empty Harmony cluster 2"));
    }

    @Test void rejectsMalformedInputsWithoutRescalingMemberships() {
        double[][] x = {{5}, {-3}}, r = {{1}, {1}};
        int[][] ids = {{0}, {1}};
        double[] lambda = {1, 1};
        for (double[] row : new double[][]{{.1, .8}, {-.2, 1.2}, {Double.NaN, 0}, {1}}) {
            assertThrows(IllegalArgumentException.class,
                    () -> HarmonyRidge.correct(x, new double[][]{{.5, .5}, row}, ids, lambda));
        }
        for (double p : new double[]{0, -1, Double.POSITIVE_INFINITY, Double.NaN})
            assertThrows(IllegalArgumentException.class, () -> HarmonyRidge.correct(x, r, ids, new double[]{1, p}));
        for (int[][] bad : new int[][][]{{{0}, {2}}, {{0}, {-1}}, {{0, 1}, {1, 0}}, {{0}, null}})
            assertThrows(IllegalArgumentException.class, () -> HarmonyRidge.correct(x, r, bad, lambda));
        assertThrows(IllegalArgumentException.class, () -> HarmonyRidge.correct(new double[][]{{1}, {Double.NaN}}, r, ids, lambda));
        assertThrows(IllegalArgumentException.class, () -> HarmonyRidge.correct(x, new double[][]{{1}}, ids, lambda));
    }
}
