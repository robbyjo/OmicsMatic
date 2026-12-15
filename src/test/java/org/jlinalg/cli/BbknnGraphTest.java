package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.List;
import java.util.Random;
import static org.junit.jupiter.api.Assertions.*;

class BbknnGraphTest {
    private static final double[][] POINTS = {{0}, {10}, {0.5}, {3}};
    private static final List<String> BATCHES = List.of("A", "A", "B", "B");

    private static double[][] dense(BbknnGraph.Sparse graph) {
        int n = graph.indptr().length - 1;
        double[][] matrix = new double[n][n];
        for (int i = 0; i < n; i++) {
            int last = -1;
            for (int j = graph.indptr()[i]; j < graph.indptr()[i + 1]; j++) {
                int col = graph.indices()[j];
                assertTrue(col > last, "CSR column order");
                assertNotEquals(0.0, graph.data()[j]);
                matrix[i][col] = graph.data()[j];
                last = col;
            }
        }
        return matrix;
    }

    @Test void directedDistancesAndSymmetricFuzzySetMixtures() {
        for (String edition : List.of("1.4.1", "1.5.1")) {
            var output = BbknnGraph.compute(edition, POINTS, BATCHES, 1, 50, null, "l2", 0.25, 1);
            assertEquals(20, output.effectiveTrim());
            assertEquals(2, output.reportedNeighbors());
            assertArrayEquals(new int[]{1,3}, output.neighborIndices()[1]);
            assertArrayEquals(new double[]{0,7}, output.neighborDistances()[1]);
            double[][] distance = dense(output.distances());
            assertEquals(7, distance[1][3]);
            assertEquals(0, distance[3][1]);
            assertEquals(3, distance[3][0]);
            double[][] graph = dense(output.connectivities());
            assertEquals(1, graph[0][2]);
            assertEquals(0.25, graph[1][3]);
            assertEquals(0.25, graph[3][0]);
            for (int i = 0; i < graph.length; i++) {
                assertEquals(0, graph[i][i]);
                for (int j = 0; j < graph.length; j++) assertEquals(graph[i][j], graph[j][i]);
            }
        }
    }

    @Test void intersectionKeepsOnlyMutualEdges() {
        var result = BbknnGraph.compute("1.5.1", POINTS, BATCHES, 1, 1, 0, "manhattan", 0, 1);
        assertArrayEquals(new int[]{2,0}, result.connectivities().indices());
        assertArrayEquals(new double[]{1,1}, result.connectivities().data());
    }

    @Test void zeroDistanceOtherCellsHaveMembershipButNoStoredDistance() {
        var res = BbknnGraph.compute("1.4.1", new double[][]{{3},{3},{3},{3}}, BATCHES, 1, 1, 1,
                "euclidean", 1, 1);
        assertEquals(1, res.reportedNeighbors());
        assertEquals(0, res.distances().data().length);
        for (int[] order : res.neighborIndices()) assertArrayEquals(new int[]{0,2}, order);
        double[][] graph = dense(res.connectivities());
        assertEquals(1, graph[0][2]);
        assertEquals(1, graph[0][1]);
        assertTrue(res.connectivities().indptr()[1] > 1, "tied cutoff degrees may exceed trim");
    }

    @Test void kdTreeMatchesExhaustiveSelectionAcrossBatchesAndMetrics() {
        Random random = new Random(4387);
        double[][] data = new double[95][5];
        List<String> batches = new ArrayList<>();
        for (int i = 0; i < data.length; i++) {
            batches.add("B" + i % 3);
            for (int d = 0; d < data[i].length; d++) data[i][d] = random.nextDouble() * (i % 7 + 1);
        }
        for (String metric : List.of("l2", "manhattan", "chebyshev")) {
            var result = BbknnGraph.compute("1.5.1", data, batches, 4, 3, 0, metric, 1, 0.5);
            for (int i = 0; i < data.length; i++) {
                double[] distances = new double[data.length];
                for (int j = 0; j < data.length; j++) {
                    for (int k = 0; k < 3; k++) {
                        double delta = Math.abs(data[i][k] - data[j][k]);
                        if (metric.equals("manhattan")) distances[j] += delta;
                        else if (metric.equals("chebyshev")) distances[j] = Math.max(distances[j], delta);
                        else distances[j] += delta * delta;
                    }
                    if (metric.equals("l2")) distances[j] = Math.sqrt(distances[j]);
                }
                var order = Comparator.<Integer>comparingDouble(j -> distances[j]).thenComparingInt(j -> j);
                List<Integer> chosen = new ArrayList<>();
                for (int batch = 0; batch < 3; batch++) {
                    List<Integer> candidates = new ArrayList<>();
                    for (int j = batch; j < data.length; j += 3) candidates.add(j);
                    candidates.sort(order);
                    chosen.addAll(candidates.subList(0, 4));
                }
                chosen.sort(order);
                assertArrayEquals(chosen.stream().mapToInt(Integer::intValue).toArray(), result.neighborIndices()[i]);
                assertArrayEquals(chosen.stream().mapToDouble(j -> distances[j]).toArray(), result.neighborDistances()[i]);
            }
        }
    }

    @Test void trimmingUsesBothUntrimmedEndpointThresholdsAndPreservesRawRanks() {
        Random r = new Random(7329);
        double[][] x = new double[36][3];
        List<String> groups = new ArrayList<>();
        for (int i = 0; i < x.length; i++) {
            for (int d = 0; d < 3; d++) x[i][d] = r.nextDouble();
            groups.add(i % 2 == 0 ? "q" : "r");
        }
        var full = BbknnGraph.compute("1.4.1", x, groups, 4, 3, 0, "l2", 0.4, 1.25);
        var cut = BbknnGraph.compute("1.4.1", x, groups, 4, 3, 2, "l2", 0.4, 1.25);
        assertArrayEquals(full.distances().data(), cut.distances().data());
        assertArrayEquals(full.distances().indices(), cut.distances().indices());
        double[][] original = dense(full.connectivities());
        double[][] remaining = dense(cut.connectivities());
        double[] threshold = new double[x.length];
        for (int i = 0; i < x.length; i++) {
            double[] sorted = original[i].clone();
            Arrays.sort(sorted);
            threshold[i] = sorted[sorted.length - 2];
            assertArrayEquals(full.neighborIndices()[i], cut.neighborIndices()[i]);
        }
        for (int i = 0; i < x.length; i++) {
            for (int j = 0; j < x.length; j++) {
                double value = original[i][j];
                assertEquals(value >= Math.max(threshold[i], threshold[j]) ? value : 0, remaining[i][j]);
            }
        }
        assertTrue(cut.connectivities().data().length < full.connectivities().data().length);
    }

    @Test void publicationReleaseFuzzyWeightsOnEightCells() {
        double[][] x = {{0,.01},{1.11,2},{3.06,-1.32},{5.7,4.22},{-1.3,.98},{2.31,3.11},{4.4,-2.6},{7.02,3.32}};
        var groups = List.of("B","A","B","A","B","A","B","A");
        // Numeric rows returned by the two unmodified BBKNN wheels for this input.
        for (String edition : List.of("1.4.1","1.5.1")) {
            var result = BbknnGraph.compute(edition, x, groups, 2, 2, 0, "manhattan", 0.5, 0.5);
            double[][] graph = dense(result.connectivities());
            assertEquals(24, result.distances().data().length);
            assertEquals(32, result.connectivities().data().length);
            assertArrayEquals(new double[]{0,.6740753650665283,0,0,.8261447548866272,.5177652835845947,0,0},
                    graph[0], 2e-7);
            assertArrayEquals(new double[]{0,0,.2720751166343689,0,0,0,.27348384261131287,.9110608100891113},
                    graph[3], 2e-7);
        }
    }

    @Test void checksBatchCoverageEmbeddingShapeAndSupportedInputs() {
        assertThrows(IllegalArgumentException.class, () -> BbknnGraph.compute("2", POINTS, BATCHES, 1, 1, 0, "l2", 1, 1));
        assertThrows(IllegalArgumentException.class, () -> BbknnGraph.compute("1.4.1", POINTS, BATCHES, 3, 1, 0, "l2", 1, 1));
        assertThrows(IllegalArgumentException.class, () -> BbknnGraph.compute("1.5.1", POINTS, BATCHES, 1, 1, 0, "angular", 1, 1));
        assertThrows(IllegalArgumentException.class, () -> BbknnGraph.compute("1.5.1", POINTS, BATCHES, 1, 1, 0, "l2", 1.1, 1));
        assertThrows(IllegalArgumentException.class, () -> BbknnGraph.compute("1.5.1",
                new double[][]{{Double.NaN}}, List.of("a"), 1, 1, 0, "l2", 1, 1));
        assertThrows(IllegalArgumentException.class, () -> BbknnGraph.compute("1.5.1",
                new double[][]{{1},{1,2}}, List.of("a","b"), 1, 2, 0, "l2", 1, 1));
    }
}
