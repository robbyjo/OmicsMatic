/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;

import static java.lang.Double.NaN;
import static org.jlinalg.cli.PerseusImputation.prepare;
import static org.junit.jupiter.api.Assertions.*;

class PerseusImputationTest {
    private static final double EPS = 1e-12;

    @Test void retainsCompleteGroupsAcrossInterleavedColumnsInOriginalOrder() {
        double[][] raw = {
                {1, 1, 2, 2}, {2, 0, 0, 4}, {4, 4, 8, 8}, {0, 2, NaN, 4}, {8, 0, 16, NaN}
        };
        var result = prepare(raw, new int[]{1, 0, 1, 0}, 3);
        assertArrayEquals(new int[]{0, 2, 3, 4}, result.indices());
        assertArrayEquals(new int[]{1, 1, 1, 1}, result.missing());
        assertArrayEquals(new double[]{0, 0, 1, 1}, result.values()[0], EPS);
        assertArrayEquals(new double[]{2, 2, 3, 3}, result.values()[1], EPS);
        assertEquals(1, result.values()[2][1], EPS);
        assertEquals(4, result.values()[3][2], EPS);
    }

    @Test void fitsShiftedSampleDistributionsAfterFiltering() {
        double[][] raw = {
                {1, 1, 4, 4}, {2, 2, 16, 16}, {4, 4, 64, 64}, {8, 8, 0, NaN}, {1e100, 0, NaN, 1e100}
        };
        var result = prepare(raw, new int[]{0, 0, 1, 1}, 17);
        double sd = Math.sqrt(5.0 / 3);
        double center = 1.5 - 2.4 * sd;
        assertArrayEquals(new double[]{center, center, -0.8, -0.8}, result.centers(), EPS);
        assertArrayEquals(new double[]{0.3 * sd, 0.3 * sd, 0.6, 0.6}, result.scales(), EPS);
        assertArrayEquals(new int[]{0, 0, 1, 1}, result.missing());
    }

    @Test void fixedGaussianSequenceVisitsOnlyMissingCellsColumnFirst() {
        double[][] raw = {{NaN, 2}, {1, 0}, {2, 1}, {4, NaN}, {-0.0, 4}};
        var result = prepare(raw, new int[]{0, 1}, 7);
        var v = result.values();
        // Independent seeded .NET draws transformed by the polar method, seed 7.
        assertEquals(-1.4 + 0.3 * 0.9549551944201929, v[0][0], EPS);
        assertEquals(-1.4 - 0.3 * 0.3003838719294502, v[4][0], EPS);
        assertEquals(-1.4 - 0.3 * 0.41934748031993935, v[1][1], EPS);
        assertEquals(-1.4 + 0.3 * 0.15073360211867332, v[3][1], EPS);
        assertArrayEquals(new double[]{1, 0}, v[2], EPS);
        assertArrayEquals(new int[]{2, 2}, result.missing());
    }

    @Test void keepsAllFinitePositiveValuesIncludingThoseBelowOne() {
        double[][] raw = {{Double.MIN_VALUE, 0.5}, {Double.MAX_VALUE, 1}};
        var result = prepare(raw, new int[]{0, 0}, 1);
        assertArrayEquals(new double[]{-1074, -1}, result.values()[0], EPS);
        assertArrayEquals(new double[]{1024, 0}, result.values()[1], EPS);
    }

    @Test void deterministicAndIndependentOfCallerStorage() {
        double[][] raw = {{1, 1}, {2, 2}, {4, 0}};
        int[] groups = {0, 1};
        var first = prepare(raw, groups, -7);
        var same = prepare(raw, groups, -7);
        var other = prepare(raw, groups, 8);
        assertArrayEquals(first.values()[2], same.values()[2]);
        assertNotEquals(first.values()[2][1], other.values()[2][1]);
        assertEquals(first.values()[2][0], other.values()[2][0]);
        first.values()[0][0] = -100;
        assertArrayEquals(new double[]{1, 1}, raw[0]);
        assertArrayEquals(new double[]{2, 2}, raw[1]);
        assertArrayEquals(new double[]{4, 0}, raw[2]);
        assertArrayEquals(new int[]{0, 1}, groups);
    }

    @Test void completeSingletonAndConstantSamplesDoNotNeedEstimates() {
        for (double[][] raw : new double[][][]{{{2}}, {{2}, {2}}}) {
            var result = prepare(raw, new int[]{0}, 4);
            assertEquals(raw.length, result.indices().length);
            assertEquals(1, result.values()[0][0], EPS);
            assertEquals(0, result.missing()[0]);
            assertTrue(Double.isNaN(result.centers()[0]));
            assertTrue(Double.isNaN(result.scales()[0]));
        }
    }

    @Test void noCompleteGroupsReturnAnEmptySelection() {
        var result = prepare(new double[][]{{1, NaN}, {0, 2}}, new int[]{0, 0}, 1);
        assertEquals(0, result.indices().length);
        assertEquals(0, result.values().length);
        assertArrayEquals(new double[]{NaN, NaN}, result.centers());
        assertArrayEquals(new double[]{NaN, NaN}, result.scales());
        assertArrayEquals(new int[]{0, 0}, result.missing());
    }

    @Test void emptyInputStillPreservesSampleCount() {
        var result = prepare(new double[0][], new int[]{0, 0, 1}, 5);
        assertEquals(0, result.values().length);
        assertArrayEquals(new double[]{NaN, NaN, NaN}, result.scales());
        assertArrayEquals(new int[]{0, 0, 0}, result.missing());
    }

    @Test void oneObservationCannotSupplyAStandardDeviation() {
        var error = assertThrows(IllegalArgumentException.class,
                () -> prepare(new double[][]{{1, 4}, {2, 0}}, new int[]{0, 1}, 1));
        assertTrue(error.getMessage().contains("sample column 2"));
        assertTrue(error.getMessage().contains("two observations"));
    }

    @Test void whollyMissingSampleCannotBorrowAnotherSamplesDistribution() {
        var error = assertThrows(IllegalArgumentException.class,
                () -> prepare(new double[][]{{0, 1}, {NaN, 2}}, new int[]{0, 1}, 1));
        assertTrue(error.getMessage().contains("sample column 1"));
    }

    @Test void refusesConstantObservedValuesForImputation() {
        var error = assertThrows(IllegalArgumentException.class,
                () -> prepare(new double[][]{{1, 3}, {2, 3}, {4, 0}}, new int[]{0, 1}, 1));
        assertTrue(error.getMessage().contains("zero log2 variance"));
    }

    @Test void rejectsNegativeOrInfiniteValuesEvenOnExcludedRows() {
        for (double bad : new double[]{-1, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
            var error = assertThrows(IllegalArgumentException.class,
                    () -> prepare(new double[][]{{2, 4}, {NaN, bad}}, new int[]{0, 0}, 1));
            assertTrue(error.getMessage().contains("row 2, sample column 2"));
        }
    }

    @Test void rejectsMalformedMatrices() {
        int[] groups = {0};
        assertThrows(IllegalArgumentException.class, () -> prepare(null, groups, 0));
        assertThrows(IllegalArgumentException.class, () -> prepare(new double[][]{null}, groups, 0));
        assertThrows(IllegalArgumentException.class, () -> prepare(new double[][]{{1}, {2, 3}}, groups, 0));
    }

    @Test void rejectsAbsentNegativeAndNonconsecutiveGroupCodes() {
        for (int[] groups : new int[][]{null, {}, {-1}, {1}, {0, 2, 2}, {0, Integer.MAX_VALUE}})
            assertThrows(IllegalArgumentException.class, () -> prepare(new double[0][], groups, 0));
    }
}
