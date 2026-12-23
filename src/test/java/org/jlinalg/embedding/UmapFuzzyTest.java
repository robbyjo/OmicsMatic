/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import java.util.Arrays;
import java.util.Comparator;
import java.util.Random;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class UmapFuzzyTest {
    private static final double ALPHA = Math.log(3) / Math.log(2) - 1;

    private static UmapFuzzy.Graph line(double connectivity, double mix) {
        return UmapFuzzy.build(new double[][]{{0}, {1}, {3}, {7}}, 3, "euclidean", connectivity, mix);
    }

    private static double edge(UmapFuzzy.Graph graph, int row, int col) {
        int index = Arrays.binarySearch(graph.columns(), graph.offsets()[row], graph.offsets()[row+1], col);
        return index < 0 ? 0 : graph.weights()[index];
    }

    private static void checkGraph(UmapFuzzy.Graph graph, int rows) {
        assertEquals(rows + 1, graph.offsets().length);
        assertEquals(0, graph.offsets()[0]);
        assertEquals(graph.weights().length, graph.offsets()[rows]);
        assertEquals(graph.weights().length, graph.columns().length);
        assertEquals(rows, graph.rhos().length);
        assertEquals(rows, graph.sigmas().length);
        for (int row = 0; row < rows; row++) {
            assertTrue(graph.offsets()[row] <= graph.offsets()[row+1]);
            assertTrue(graph.sigmas()[row] > 0 && Double.isFinite(graph.sigmas()[row]));
            assertTrue(graph.rhos()[row] >= 0 && Double.isFinite(graph.rhos()[row]));
            int last = -1;
            for (int i = graph.offsets()[row]; i < graph.offsets()[row+1]; i++) {
                int col = graph.columns()[i];
                assertTrue(col > last && col < rows && col != row);
                assertTrue(graph.weights()[i] > 0 && graph.weights()[i] <= 1);
                assertEquals(graph.weights()[i], edge(graph, col, row));
                last = col;
            }
        }
    }

    @Test void oneFullAndOneFractionalNeighbourHaveAnalyticBandwidthAndUnion() {
        var graph = line(1, 1);
        checkGraph(graph, 4);
        // Each directed row has mass 1 + exp(-gap/sigma) = log2(3).
        double scale = -1 / Math.log(ALPHA);
        assertArrayEquals(new double[]{1, 1, 2, 4}, graph.rhos());
        assertArrayEquals(new double[]{2*scale, scale, scale, 2*scale}, graph.sigmas(), 2e-4);
        assertArrayEquals(new int[]{0, 2, 5, 8, 10}, graph.offsets());
        assertArrayEquals(new int[]{1, 2, 0, 2, 3, 0, 1, 3, 1, 2}, graph.columns());
        assertEquals(1, edge(graph, 0, 1));
        assertEquals(2*ALPHA - ALPHA*ALPHA, edge(graph, 0, 2), 2e-5);
        assertEquals(1, edge(graph, 1, 2), 1e-7);
        assertEquals(ALPHA, edge(graph, 1, 3), 1e-5);
        assertEquals(1, edge(graph, 2, 3));
    }

    @Test void intersectionRemovesUnilateralEdgesAndMixInterpolates() {
        var union = line(1, 1);
        var both = line(1, 0);
        var mixed = line(1, 0.25);
        checkGraph(both, 4);
        checkGraph(mixed, 4);
        assertArrayEquals(new int[]{0, 2, 4, 6, 6}, both.offsets());
        assertEquals(ALPHA*ALPHA, edge(both, 0, 2), 2e-5);
        assertEquals(ALPHA, edge(both, 1, 2), 1e-5);
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                assertEquals(.25*edge(union, i, j) + .75*edge(both, i, j), edge(mixed, i, j), 2e-7);
    }

    @Test void localConnectivityInterpolatesPositiveDistancesAndSaturates() {
        assertArrayEquals(new double[]{0.5, 0.5, 1, 2}, line(0.5, 1).rhos());
        assertArrayEquals(new double[]{2, 1.5, 2.5, 5}, line(1.5, 1).rhos());
        assertArrayEquals(new double[]{3, 2, 3, 6}, line(30, 1).rhos());
        var graph = line(0, 1);
        assertArrayEquals(new double[4], graph.rhos());
        double sigma = graph.sigmas()[0];
        assertEquals(1 + ALPHA, Math.exp(-1 / sigma) + Math.exp(-3 / sigma), 1.1e-5);
        var repeated = UmapFuzzy.build(new double[][]{{0}, {0}, {3}, {7}}, 4, "euclidean", 1.5, 1);
        assertEquals(5, repeated.rhos()[0]);
    }

    @Test void bandwidthFloorsIncludeSelfAndDistinguishRowFromGlobalMean() {
        var graph = UmapFuzzy.build(new double[][]{{0}, {0}, {0}, {30}}, 3, "euclidean", 1, 1);
        checkGraph(graph, 4);
        assertArrayEquals(new double[]{0, 0, 0, 30}, graph.rhos());
        assertArrayEquals(new double[]{.005, .005, .005, .020}, graph.sigmas(), 1e-9);
    }

    @Test void selfIsAlwaysReservedAndOtherTiesPreferLowerIndices() {
        double[][] data = {{0}, {0}, {0}, {5}};
        var graph = UmapFuzzy.build(data, 2, "euclidean", 1, 1);
        checkGraph(graph, 4);
        assertArrayEquals(new int[]{0, 3, 4, 5, 6}, graph.offsets());
        assertArrayEquals(new int[]{1, 2, 3, 0, 0, 0}, graph.columns());
        assertArrayEquals(new double[]{1, 1, 1, 1}, graph.sigmas());
        assertArrayEquals(new double[]{0, 0, 0, 5}, graph.rhos());
        var rounded = UmapFuzzy.build(new double[][]{{0}, {1.000000001}, {1}}, 2, "euclidean", 1, 1);
        assertEquals(1, edge(rounded, 1, 2));
        assertEquals(1, edge(rounded, 0, 1));
        assertEquals(0, edge(rounded, 0, 2));
    }

    @Test void cosineUsesUnitDistanceForDistinctZeroRowsAndDisconnectsAntipodes() {
        var graph = UmapFuzzy.build(new double[][]{{1, 0}, {2, 0}, {0, 0}, {0, 0}}, 2, "cosine", 1, 1);
        checkGraph(graph, 4);
        assertArrayEquals(new double[]{0, 0, 1, 1}, graph.rhos());
        assertArrayEquals(new int[]{1, 2, 3, 0, 0, 0}, graph.columns());
        double[][] triangle = {{1, 0}, {-1, 0}, {0, 1}};
        var connected = UmapFuzzy.build(triangle, 2, "cosine", 1, 1);
        assertEquals(0, edge(connected, 0, 1));
        assertEquals(1, edge(connected, 0, 2));
        assertEquals(1, edge(connected, 1, 2));
        var error = assertThrows(IllegalArgumentException.class,
                () -> UmapFuzzy.build(triangle, 3, "cosine", 1, 1));
        assertTrue(error.getMessage().contains("precomputed graph"));
    }

    @Test void exactSearchAgreesWithExhaustiveDistanceOrdering() {
        Random random = new Random(272);
        int n = 41;
        double[][] data = new double[n][3];
        for (double[] row : data)
            for (int c = 0; c < row.length; c++) row[c] = random.nextInt(100);
        for (int k : new int[]{4, 7, 10, 23, n}) {
            var graph = UmapFuzzy.build(data, k, "euclidean", k, 1);
            checkGraph(graph, n);
            // Saturated connectivity gives the union of the unweighted neighbourhoods.
            boolean[][] expected = new boolean[n][n];
            for (int i = 0; i < n; i++) {
                double[] d = new double[n];
                Integer[] order = new Integer[n];
                for (int j = 0; j < n; j++) {
                    order[j] = j;
                    double x = data[i][0] - data[j][0], y = data[i][1] - data[j][1];
                    d[j] = i == j ? Double.POSITIVE_INFINITY
                            : (float)Math.hypot(Math.hypot(x, y), data[i][2] - data[j][2]);
                }
                Arrays.sort(order, Comparator.comparingDouble(j -> d[j]));
                assertEquals(d[order[k-2]], graph.rhos()[i]);
                for (int j = 0; j < k-1; j++) expected[i][order[j]] = expected[order[j]][i] = true;
            }
            for (int i = 0; i < n; i++)
                for (int j = 0; j < n; j++)
                    assertEquals(expected[i][j] ? 1.0 : 0.0, edge(graph, i, j));
        }
    }

    @Test void precomputedDistancesProduceTheSameGraphAsTheOriginalFeatureVectors() {
        double[][] distances = {{0,1,3,7}, {1,0,2,6}, {3,2,0,4}, {7,6,4,0}};
        for (double mix : new double[]{0, .35, 1}) {
            var expected = line(1.25, mix);
            var actual = UmapFuzzy.build(distances, 3, "precomputed", 1.25, mix);
            checkGraph(actual, 4);
            assertArrayEquals(expected.offsets(), actual.offsets());
            assertArrayEquals(expected.columns(), actual.columns());
            assertArrayEquals(expected.weights(), actual.weights());
            assertArrayEquals(expected.rhos(), actual.rhos());
            assertArrayEquals(expected.sigmas(), actual.sigmas());
        }
    }

    @Test void zeroDistancesKeepSelfReservedAndTiedObservationsInIndexOrder() {
        double[][] distances = {{0,0,0,5}, {-0.0,0,0,5}, {0,0,-0.0,5}, {5,5,5,0}};
        var graph = UmapFuzzy.build(distances, 2, "precomputed", 1, 1);
        checkGraph(graph, 4);
        assertArrayEquals(new int[]{0,3,4,5,6}, graph.offsets());
        assertArrayEquals(new int[]{1,2,3,0,0,0}, graph.columns());
        assertArrayEquals(new double[]{0,0,0,5}, graph.rhos());
        assertEquals(Double.doubleToRawLongBits(-0.0), Double.doubleToRawLongBits(distances[1][0]));
    }

    @Test void validatePrecomputedPairsAtInputPrecisionEvenWhenTheyWouldBeDiscarded() {
        for (double[][] bad : new double[][][]{
                {{0}, {0}}, {{0,1}, null}, {{0,1}, {1}}, {{0,1}, {1,1e-80}},
                {{0,-1}, {-1,0}}, {{0,Double.NaN}, {Double.NaN,0}},
                {{0,Double.POSITIVE_INFINITY}, {Double.POSITIVE_INFINITY,0}},
                {{0,Double.MAX_VALUE}, {Double.MAX_VALUE,0}},
                {{0,1,2.000000001}, {1,0,1}, {2,1,0}}})
            assertThrows(IllegalArgumentException.class, () -> UmapFuzzy.build(bad, 2, "precomputed", 1, 1));
    }

    @Test void rejectsInvalidShapesValuesAndOptions() {
        double[][] data = {{0}, {1}};
        for (double[][] bad : new double[][][]{null, {}, {{1}}, {{}, {}}, {{1}, null}, {{1}, {1, 2}},
                {{1}, {Double.NaN}}, {{1}, {Double.POSITIVE_INFINITY}}, {{1}, {Double.MAX_VALUE}},
                {{Float.MAX_VALUE}, {-Float.MAX_VALUE}}})
            assertThrows(IllegalArgumentException.class, () -> UmapFuzzy.build(bad, 2, "euclidean", 1, 1));
        for (int k : new int[]{1, 3})
            assertThrows(IllegalArgumentException.class, () -> UmapFuzzy.build(data, k, "euclidean", 1, 1));
        for (String metric : new String[]{null, "l1"})
            assertThrows(IllegalArgumentException.class, () -> UmapFuzzy.build(data, 2, metric, 1, 1));
        for (double bad : new double[]{-1, Double.NaN, Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> UmapFuzzy.build(data, 2, "cosine", bad, 1));
        for (double bad : new double[]{-.1, 1.1, Double.NaN, Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> UmapFuzzy.build(data, 2, "cosine", 1, bad));
    }
}
