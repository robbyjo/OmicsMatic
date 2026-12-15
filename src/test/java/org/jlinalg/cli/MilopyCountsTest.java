package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class MilopyCountsTest {
    @Test void overlappingMembershipIsCountedBySampleIncludingEmptyNeighborhoods() {
        var got = MilopyCounts.count(4, new int[]{0, 2, 4, 5, 6, 6}, new int[]{0, 1, 0, 2, 1, 2},
            Arrays.asList("B", "A", "B", null, "C"), null);
        assertEquals(List.of("A", "B", "C"), got.samples());
        assertArrayEquals(new int[]{0, 2, 3, 4, 4}, got.rowOffsets());
        assertArrayEquals(new int[]{0, 1, 1, 0}, got.sampleIndices());
        assertArrayEquals(new long[]{1, 1, 2, 1}, got.counts());
    }

    @Test void categoryOrderMissingSamplesAndIntegerMembershipsArePreserved() {
        var got = MilopyCounts.count(2, new int[]{0, 3, 4, 5}, new int[]{1, 1, 0, 1, 0},
            new int[]{Integer.MAX_VALUE, 2, 0, 5, 9}, Arrays.asList("s1", "s2", null),
            List.of("unused", "s2", "s1"));
        assertEquals(List.of("unused", "s2", "s1"), got.samples());
        assertArrayEquals(new int[]{0, 0, 2}, got.rowOffsets());
        assertArrayEquals(new int[]{1, 2}, got.sampleIndices());
        assertArrayEquals(new long[]{5, 2147483649L}, got.counts());
    }

    @Test void emptyGroupsAndUnicodeSampleOrderAgreeWithPandasStringLabels() {
        var empty = MilopyCounts.count(2, new int[]{0}, new int[]{}, List.of(), List.of("unused"));
        assertEquals(List.of("unused"), empty.samples());
        assertArrayEquals(new int[]{0, 0, 0}, empty.rowOffsets());
        assertArrayEquals(new long[]{}, empty.counts());
        var noLevels = MilopyCounts.count(0, new int[]{0, 0}, new int[]{}, Arrays.asList((String)null), null);
        assertEquals(List.of(), noLevels.samples());
        String latin = "\u00fe", supplementary = "\ud800\udc00", bmp = "\ue000";
        var unicode = MilopyCounts.count(0, new int[]{0, 0, 0, 0}, new int[]{},
            List.of(supplementary, latin, bmp), null);
        assertEquals(List.of(latin, bmp, supplementary), unicode.samples());
    }

    @Test void malformedSparseCoordinatesAndLevelsAreRejected() {
        assertThrows(IllegalArgumentException.class, () -> MilopyCounts.count(2, new int[]{0, 3, 2},
            new int[]{0, 1}, List.of("a", "b"), null));
        assertThrows(IllegalArgumentException.class, () -> MilopyCounts.count(1, new int[]{0, 1},
            new int[]{1}, List.of("a"), null));
        assertThrows(IllegalArgumentException.class, () -> MilopyCounts.count(1, new int[]{0, 1},
            new int[]{0}, new int[]{-1}, List.of("a"), null));
        assertThrows(IllegalArgumentException.class, () -> MilopyCounts.count(1, new int[]{0, 1},
            new int[]{0}, List.of("a"), List.of("b")));
        assertThrows(IllegalArgumentException.class, () -> MilopyCounts.count(0, new int[]{0},
            new int[]{}, List.of(), List.of("x", "x")));
    }

    @Test void sparseAggregationMatchesIndependentDenseTabulation() {
        Random random = new Random(189);
        int[][] table = new int[37][6];
        int[] ptr = new int[322];
        List<Integer> index = new ArrayList<>(), value = new ArrayList<>();
        List<String> levels = List.of("z", "a", "unused", "b", "c", "d");
        List<String> samples = new ArrayList<>();
        for (int c = 0; c < ptr.length - 1; c++) {
            int sample = random.nextInt(6);
            samples.add(sample == 2 ? null : levels.get(sample));
            int k = random.nextInt(23);
            for (int i = 0; i < k; i++) {
                int n = random.nextInt(37), count = random.nextInt(7);
                index.add(n);
                value.add(count);
                if (sample != 2) table[n][sample] += count;
            }
            ptr[c + 1] = index.size();
        }
        var result = MilopyCounts.count(table.length, ptr, index.stream().mapToInt(i -> i).toArray(),
            value.stream().mapToInt(i -> i).toArray(), samples, levels);
        for (int r = 0; r < table.length; r++) {
            long[] actual = new long[levels.size()];
            for (int e = result.rowOffsets()[r]; e < result.rowOffsets()[r + 1]; e++) {
                actual[result.sampleIndices()[e]] = result.counts()[e];
            }
            assertArrayEquals(Arrays.stream(table[r]).asLongStream().toArray(), actual);
        }
    }

    @Test void weightedFdrRetainsNeighbourOrderAndOriginalMissingTests() {
        for (String edition : List.of("0.0.999", "0.1.1")) {
            double[] p = {.3, .01, .13, Double.NaN, .01};
            double[] distance = {1, 2, 4, 0, 1};
            assertArrayEquals(new double[]{.3, .01*2.75/1.5, .13*2.75/1.75, Double.NaN, .01*2.75/1.5},
                MilopyCounts.spatialFdr(edition, p, distance), 1e-14);
            assertArrayEquals(new double[]{.1, .1, .5}, MilopyCounts.spatialFdr(edition,
                new double[]{.02, .05, .5}, new double[]{0, 1, 1}), 1e-14);
        }
    }

    @Test void historicalClippingChangesUndefinedResults() {
        double n = Double.NaN, inf = Double.POSITIVE_INFINITY;
        double[] p = {0, .2, n}, distances = {0, inf, 5};
        assertArrayEquals(new double[]{1, 1, n}, MilopyCounts.spatialFdr("0.0.999", p, distances));
        assertArrayEquals(new double[]{n, n, n}, MilopyCounts.spatialFdr("0.1.1", p, distances));
        assertArrayEquals(new double[]{1, 1, n}, MilopyCounts.spatialFdr("0.0.999", p, new double[]{1, n, 1}));
        assertArrayEquals(new double[]{n, n, n}, MilopyCounts.spatialFdr("0.1.1", p, new double[]{1, n, 1}));
        assertArrayEquals(new double[]{}, MilopyCounts.spatialFdr("0.1.1", new double[]{}, new double[]{}));
    }

    @Test void zeroPValueAndZeroWeightTiesFollowTheOriginalScalarSort() {
        // Under the NumPy 1.26.4 AVX-512 argsort, row 5 starts with zero cumulative weight.
        // The scalar sort instead places positive-weight row 4 first.
        double[] p = {1, .1, .1, .03, 0, 0, 1, 0, 0};
        double[] d = {0, 0, 1 / .3, 0, 1 / .3, 0, 0, 1 / .3, 0};
        assertTrue(MilopyCounts.hasBackendSensitiveTies(p, d));
        assertEquals(0.0, MilopyCounts.spatialFdr("0.1.1", p, d)[5]);
        assertFalse(MilopyCounts.hasBackendSensitiveTies(new double[]{.01, .01}, new double[]{0, 1}));
        assertFalse(MilopyCounts.hasBackendSensitiveTies(new double[]{0, 0}, new double[]{0, 0}));
        assertFalse(MilopyCounts.hasBackendSensitiveTies(new double[]{0, 0, .01},
            new double[]{0, 1, Double.NaN}));
    }

    @Test void invalidEditionOrAdjustmentInputIsRejected() {
        assertThrows(IllegalArgumentException.class,
            () -> MilopyCounts.spatialFdr("0.1.0", new double[]{}, new double[]{}));
        assertThrows(IllegalArgumentException.class,
            () -> MilopyCounts.spatialFdr("0.1.1", new double[]{}, new double[]{3}));
        assertThrows(IllegalArgumentException.class,
            () -> MilopyCounts.spatialFdr("0.1.1", new double[]{1.2}, new double[]{1}));
        assertThrows(IllegalArgumentException.class,
            () -> MilopyCounts.spatialFdr("0.1.1", new double[]{.3}, new double[]{-1}));
    }
}
