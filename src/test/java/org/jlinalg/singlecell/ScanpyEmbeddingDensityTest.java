/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.ScanpyEmbeddingDensity.*;
import static org.jlinalg.singlecell.ScanpyEmbeddingDensity.Profile.*;

class ScanpyEmbeddingDensityTest {
    // scipy.stats.gaussian_kde and Scanpy tl.embedding_density, evaluated at the input cells.
    private static final double[] RAW = {
            0.039664684640580684, 0.03285718736275931, 0.04488517412030157, 0.028710160720151985};
    private static final double[] SCALED = {0.6772497585892198, 0.2563847423192228, 1.0, 0.0};

    @Test void pooledReferenceForBothProfiles() {
        for (var profile : Profile.values()) {
            var r = compute(new double[]{0,1,0,5}, new double[]{1,3,2,0}, profile);
            assertArrayEquals(RAW, r.raw(), 1e-14);
            assertArrayEquals(SCALED, r.density(), 1e-13);
            assertEquals(0, r.unassigned());
            assertEquals(1, r.groups().size());
            var g = r.groups().get(0);
            assertEquals(Status.OK, g.status());
            assertEquals(4, g.size());
            assertEquals(Math.pow(4, -1.0/6), g.factor(), 1e-15);
            assertEquals(RAW[3], g.minimum(), 1e-14);
            assertEquals(RAW[2], g.maximum(), 1e-14);
        }
    }

    @Test void interleavedCategoriesFitAndScaleIndependently() {
        // Code 0 reverses code 1's cells under (x,y) -> (10-2x, 3y-4).
        // Its raw density divides by the absolute Jacobian, while its scaled values are invariant.
        var r = compute(new double[]{0,0,1,10,123,0,8,5,10}, new double[]{1,-4,3,2,456,2,5,0,-1},
                new int[]{1,0,1,0,-1,1,0,1,0}, 2, SCANPY_1_13_0);
        int[] original = {0,2,5,7}, transformed = {8,6,3,1};
        for (int i=0; i<4; i++) {
            assertEquals(RAW[i], r.raw()[original[i]], 1e-14);
            assertEquals(RAW[i]/6, r.raw()[transformed[i]], 1e-14);
            assertEquals(SCALED[i], r.density()[original[i]], 1e-13);
            assertEquals(SCALED[i], r.density()[transformed[i]], 1e-13);
        }
        assertEquals(1, r.unassigned());
        assertTrue(Double.isNaN(r.raw()[4]));
        assertEquals(0.0, r.density()[4]);
        for (int code=0; code<2; code++) {
            var g = r.groups().get(code);
            assertEquals(code, g.code());
            assertEquals(4, g.size());
            assertEquals(Status.OK, g.status());
        }
    }

    @Test void sparseAndUnusedLevelsDoNotContaminateValidResults() {
        double[] x = {0,1,0,5,6,7}, y = {1,3,2,0,8,9};
        int[] codes = {0,0,0,0,2,2};
        var r = compute(x, y, codes, 3, SCANPY_1_13_0);
        assertEquals(0, r.groups().get(1).size());
        assertEquals(2, r.groups().get(2).size());
        assertEquals(Status.TOO_FEW, r.groups().get(1).status());
        assertEquals(Status.TOO_FEW, r.groups().get(2).status());
        for (int i=0; i<4; i++) assertEquals(SCALED[i], r.density()[i], 1e-13);
        for (int i=4; i<6; i++) {
            assertTrue(Double.isNaN(r.raw()[i]));
            assertTrue(Double.isNaN(r.density()[i]));
        }
        assertThrows(IllegalArgumentException.class, () -> compute(x, y, codes, 3, SCANPY_1_10_4));
        assertThrows(IllegalArgumentException.class,
                () -> compute(new double[]{0,1}, new double[]{1,0}, SCANPY_1_10_4));
    }

    @Test void singularCovarianceHasProfileSpecificFailure() {
        assertSingular(new double[]{2,2,2,2}, new double[]{0,1,2,3});
    }

    @Test void exactLinesStaySingularDespiteCovarianceRoundoff() {
        double[] constant = new double[12];
        java.util.Arrays.fill(constant, 7.1);
        assertSingular(new double[]{1,2,3,4,5,6,7,8,9,10,11,12}, constant);
        assertSingular(new double[]{1,2,3,4,5}, new double[]{2,4,6,8,10});
    }

    private static void assertSingular(double[] x, double[] y) {
        var r = compute(x, y, SCANPY_1_13_0);
        assertEquals(Status.SINGULAR, r.groups().get(0).status());
        for (double z : r.raw()) assertTrue(Double.isNaN(z));
        for (double z : r.density()) assertTrue(Double.isNaN(z));
        assertThrows(IllegalArgumentException.class, () -> compute(x, y, SCANPY_1_10_4));
    }

    @Test void triangleWarnsAboutRoundoffSensitiveRescaling() {
        var r = compute(new double[]{0,1,0}, new double[]{0,0,1}, SCANPY_1_13_0);
        var g = r.groups().get(0);
        assertTrue(g.status() == Status.CONSTANT || g.status() == Status.UNSTABLE_RANGE);
        for (double z : r.raw()) assertEquals(g.maximum(), z, 1e-14);
        if (g.maximum() == g.minimum()) {
            assertEquals(Status.CONSTANT, g.status());
            for (double z : r.density()) assertTrue(Double.isNaN(z));
        } else {
            assertEquals(Status.UNSTABLE_RANGE, g.status());
            for (double z : r.density()) assertTrue(z >= 0 && z <= 1);
        }
    }

    @Test void centralGridCellIsDensestWithSymmetricCorners() {
        var r = compute(new double[]{-1,0,1,-1,0,1,-1,0,1}, new double[]{-1,-1,-1,0,0,0,1,1,1},
                SCANPY_1_13_0);
        assertEquals(1.0, r.density()[4]);
        for (int i : new int[]{0,2,6,8}) assertEquals(0.0, r.density()[i], 1e-13);
        for (int i : new int[]{1,3,5,7}) assertTrue(r.density()[i] > 0 && r.density()[i] < 1);
    }

    @Test void rejectInvalidInputsBeforeEstimation() {
        double[] x = {1,2}, y = {3,4};
        assertThrows(IllegalArgumentException.class, () -> compute(new double[0], new double[0], SCANPY_1_13_0));
        assertThrows(IllegalArgumentException.class, () -> compute(x, new double[1], SCANPY_1_13_0));
        assertThrows(IllegalArgumentException.class, () -> compute(x, y, new int[1], 1, SCANPY_1_13_0));
        assertThrows(IllegalArgumentException.class, () -> compute(x, y, new int[]{0,1}, 1, SCANPY_1_13_0));
        assertThrows(IllegalArgumentException.class, () -> compute(x, y, new int[]{-2,0}, 1, SCANPY_1_13_0));
        assertThrows(IllegalArgumentException.class, () -> compute(x, y, new int[2], -1, SCANPY_1_13_0));
        for (double bad : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> compute(x, new double[]{bad,4}, SCANPY_1_13_0));
    }
}
