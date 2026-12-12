/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import org.jlinalg.genetics.NumpyGeneLd.Missing;

class NumpyGeneLdTest {
    @Test void countedAlleleFlipReversesSignedLdAndPreservesMaf() {
        double[][] genotypes = {{0, 0, 1, 2}, {2, 2, 1, 0}, {0, 1, 0, 1}};
        var r = NumpyGeneLd.compute(genotypes, null, Missing.PROPAGATE, false);
        assertArrayEquals(new double[] {.375, .625, .25}, r.frequency());
        assertArrayEquals(new double[] {.375, .375, .25}, r.maf());
        assertArrayEquals(new int[] {4, 4, 4}, r.called());
        assertEquals(-1, r.ld()[0][1], 1e-14);
        assertEquals(1 / Math.sqrt(11), r.ld()[0][2], 1e-14);
        assertEquals(-1 / Math.sqrt(11), r.ld()[1][2], 1e-14);
        for (int i = 0; i < 3; i++) {
            assertEquals(1, r.ld()[i][i]);
            for (int j = 0; j < 3; j++) assertEquals(r.ld()[i][j], r.ld()[j][i]);
        }
    }

    @Test void fullCohortFrequenciesAndSubsetMeansUseDifferentDenominators() {
        double nan = Double.NaN;
        double[][] x = {{0, 1, nan, 2, 2, 2}, {0, 0, 2, 2, 0, 1}};
        boolean[] subset = {true, true, true, true, false, false};
        var r = NumpyGeneLd.compute(x, subset, Missing.MEAN, false);
        assertArrayEquals(new int[] {5, 6}, r.called());
        assertArrayEquals(new int[] {3, 4}, r.ldCalled());
        assertArrayEquals(new double[] {.7, 5.0 / 12}, r.frequency(), 1e-15);
        assertEquals(1 / Math.sqrt(2), r.ld()[0][1], 1e-14);
        var prop = NumpyGeneLd.compute(x, subset, Missing.PROPAGATE, false);
        assertTrue(Double.isNaN(prop.frequency()[0]));
        assertTrue(Double.isNaN(prop.ld()[0][0]));
        assertTrue(Double.isNaN(prop.ld()[0][1]));
        assertEquals(1, prop.ld()[1][1]);
        subset[2] = false;
        var cleanSubset = NumpyGeneLd.compute(x, subset, Missing.PROPAGATE, false);
        assertTrue(Double.isNaN(cleanSubset.frequency()[0]));
        assertEquals(Math.sqrt(.75), cleanSubset.ld()[0][1], 1e-14);
        assertThrows(IllegalArgumentException.class, () -> NumpyGeneLd.compute(x, subset, Missing.ERROR, false));
        assertTrue(Double.isNaN(x[0][2]));
    }

    @Test void onlyObservedBoundaryFixedSubsetsHaveOptionalIdentityCompletion() {
        double nan = Double.NaN;
        double[][] x = {
                {0, 0, 0, 1, nan}, {2, 2, 2, 1, 2}, {1, 1, 1, 0, 0},
                {nan, nan, nan, 0, 1}, {0, nan, 0, 2, 2}, {0, 0, 0, 0, 0}, {0, 1, 2, 0, 0}};
        boolean[] subset = {true, true, true, false, false};
        var prop = NumpyGeneLd.compute(x, subset, Missing.PROPAGATE, true);
        assertArrayEquals(new boolean[] {true, true, false, false, false, false, false}, prop.identityCompleted());
        assertArrayEquals(new int[] {3, 3, 3, 0, 2, 3, 3}, prop.ldCalled());
        assertEquals(0, prop.ld()[0][1]);
        assertEquals(1, prop.ld()[0][0]);
        assertEquals(0, prop.ld()[0][6]);
        assertEquals(1, prop.ld()[6][6]);
        for (int j : new int[] {2, 3, 4, 5}) {
            for (double value : prop.ld()[j]) assertTrue(Double.isNaN(value));
        }
        var mean = NumpyGeneLd.compute(x, subset, Missing.MEAN, true);
        assertTrue(mean.identityCompleted()[4]);
        assertFalse(mean.identityCompleted()[3]);
        var raw = NumpyGeneLd.compute(x, subset, Missing.MEAN, false);
        assertTrue(Double.isNaN(raw.ld()[0][0]));
        assertTrue(Double.isNaN(raw.ld()[0][6]));
    }

    @Test void sparseSignedLdMatchesSingletonAnalyticValuesAndDenseColumn() {
        int n = 10000;
        double[][] x = new double[4][n];
        x[0][0] = 1;
        x[1][1] = 1;
        Arrays.fill(x[2], 2);
        x[2][0] = 1;
        for (int i = 0; i < n; i++) x[3][i] = i % 2 == 0 ? 0 : 2;
        var r = NumpyGeneLd.compute(x, null, Missing.ERROR, false);
        assertEquals(.5 / n, r.frequency()[0], 1e-20);
        assertEquals(-1.0 / (n - 1), r.ld()[0][1], 1e-14);
        assertEquals(-1, r.ld()[0][2], 1e-14);
        assertEquals(-1 / Math.sqrt(n - 1), r.ld()[0][3], 1e-14);
        assertEquals(1 / Math.sqrt(n - 1), r.ld()[1][3], 1e-14);
    }

    @Test void smallDosageRangesRetainSignedLd() {
        double increment = 2 * Math.ulp(1.0);
        double[][] x = {{1 - increment, 1, 1 + increment}, {1 + increment, 1, 1 - increment},
                        {0, 1e-230, 2e-230}};
        var r = NumpyGeneLd.compute(x, null, Missing.ERROR, false);
        assertEquals(-1, r.ld()[0][1], 1e-14);
        assertEquals(1, r.ld()[0][2], 1e-14);
        assertEquals(-1, r.ld()[1][2], 1e-14);
    }

    @Test void fewerThanTwoSelectedSamplesAndMonomorphicDosagesHaveUndefinedLd() {
        for (boolean[] selected : new boolean[][] {{false, false}, {true, false}}) {
            var r = NumpyGeneLd.compute(new double[][] {{0, 2}}, selected, Missing.MEAN, true);
            assertEquals(.5, r.frequency()[0]);
            assertTrue(Double.isNaN(r.ld()[0][0]));
            assertFalse(r.identityCompleted()[0]);
        }
        var empty = NumpyGeneLd.compute(new double[][] {{}}, null, Missing.PROPAGATE, true);
        assertEquals(0, empty.called()[0]);
        assertTrue(Double.isNaN(empty.frequency()[0]));
        assertTrue(Double.isNaN(empty.ld()[0][0]));
        var constants = NumpyGeneLd.compute(new double[][] {{.7,.7,.7},{1,1,1}}, null, Missing.ERROR, true);
        assertTrue(Double.isNaN(constants.ld()[0][0]));
        assertTrue(Double.isNaN(constants.ld()[0][1]));
        assertTrue(Double.isNaN(constants.ld()[1][1]));
    }

    @Test void malformedMaskRaggedColumnsAndInvalidDosagesAreRejected() {
        assertThrows(IllegalArgumentException.class, () ->
                NumpyGeneLd.compute(new double[][] {{0,1}}, new boolean[1], Missing.ERROR, false));
        assertThrows(IllegalArgumentException.class, () ->
                NumpyGeneLd.compute(new double[][] {{0,1},{1}}, null, Missing.ERROR, false));
        for (double invalid : new double[] {Double.POSITIVE_INFINITY,-.1,2.1}) {
            assertThrows(IllegalArgumentException.class, () ->
                    NumpyGeneLd.compute(new double[][] {{0,invalid}}, null, Missing.MEAN, false));
        }
    }
}
