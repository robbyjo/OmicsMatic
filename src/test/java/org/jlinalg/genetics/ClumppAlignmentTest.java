/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;

import java.math.BigInteger;
import org.junit.jupiter.api.Test;
import org.jlinalg.genetics.ClumppAlignment.Method;
import org.jlinalg.genetics.ClumppAlignment.Metric;

class ClumppAlignmentTest {
    private static final double EPS = 1e-12;

    private static double[][][] challenging() {
        return new double[][][] {
            {{.5,.4,.1}, {.4,.2,.4}, {.2,.8,0}},
            {{.4,.2,.4}, {.2,.2,.6}, {.4,.4,.2}},
            {{.6,.4,0}, {0,.6,.4}, {.2,.1,.7}}
        };
    }

    @Test void exactGreedyAndVersion112ColumnGreedyReproduceIndependentReferences() {
        var q = challenging();
        var exact = ClumppAlignment.align(q, Method.FULL_SEARCH, Metric.G_PRIME, 1, 0);
        // Independent enumeration of 6^2 labelings, with the arithmetic mean over three pairs.
        assertEquals(.7350379037583856, exact.score(), EPS);
        assertArrayEquals(new int[]{0,1,2}, exact.permutations()[0]);
        assertArrayEquals(new int[]{0,1,2}, exact.permutations()[1]);
        assertArrayEquals(new int[]{0,2,1}, exact.permutations()[2]);
        assertEquals(36, exact.alignmentsTested());
        assertEquals(1, exact.ordersTested());
        assertEquals(BigInteger.valueOf(36), ClumppAlignment.fullSearchAlignments(3, 3));
        double[][] pairs = exact.pairwise();
        assertEquals((pairs[0][1] + pairs[0][2] + pairs[1][2]) / 3, exact.score(), EPS);
        assertArrayEquals(new double[]{.5,.2,.3}, exact.consensus()[0], EPS);

        var greedy = ClumppAlignment.align(q, Method.GREEDY, Metric.G_PRIME, 1, 0);
        assertEquals(.701189926893233, greedy.score(), EPS);
        var all = ClumppAlignment.align(q, Method.GREEDY, Metric.G_PRIME, 0, 0);
        assertEquals(exact.score(), all.score(), EPS);
        assertEquals(6, all.ordersTested());

        var columns = ClumppAlignment.align(q, Method.LARGE_K_GREEDY, Metric.G_PRIME, 1, 0);
        assertEquals(.6963382357932552, columns.score(), EPS);
        assertArrayEquals(new int[]{2,0,1}, columns.permutations()[1]);
        assertArrayEquals(new int[]{1,2,0}, columns.permutations()[2]);
        assertEquals(.7350379037583856, ClumppAlignment.align(q, Method.LARGE_K_GREEDY, Metric.G_PRIME, 0, 0).score(), EPS);
    }

    @Test void normalizedRowsRetainInputPrecisionAndWarnings() {
        // Both runs encode the same two rows with reversed labels; the first row has total 0.8.
        double[][][] q = {{{.2,.6},{.8,.2}}, {{.75,.25},{.2,.8}}};
        for (Metric metric : Metric.values()) for (Method method : Method.values()) {
            var result = ClumppAlignment.align(q, method, metric, 3, 37);
            assertEquals(1, result.score(), EPS);
            assertEquals(1, result.rowsOutsideTolerance());
            assertArrayEquals(new int[]{1,0}, result.permutations()[1]);
            assertArrayEquals(new double[]{.25,.75}, result.consensus()[0], EPS);
            assertArrayEquals(new double[]{.25,.75}, result.aligned()[0][0], EPS);
        }
        assertEquals(.2, q[0][0][0]);
        double[][][] boundaries = {{{.49,.49}},{{.51,.51}}};
        assertEquals(0, ClumppAlignment.align(boundaries, Method.FULL_SEARCH, Metric.G_PRIME, 1, 0).rowsOutsideTolerance());
    }

    @Test void gUsesGeometricMeanOfCenteredFrobeniusNormsAndAllowsNegativeScores() {
        var q = new double[][][] {{{1,0}},{{.51,.49}}};
        var result = ClumppAlignment.align(q, Method.FULL_SEARCH, Metric.G, 1, 4);
        double expected = 1 - Math.sqrt(2 * .49 * .49) / Math.sqrt(Math.sqrt(.5) * Math.sqrt(.0002));
        assertEquals(expected, result.score(), EPS);
        assertTrue(result.score() < 0);
        var prime = ClumppAlignment.align(q, Method.FULL_SEARCH, Metric.G_PRIME, 1, 4);
        assertEquals(.51, prime.score(), EPS);
    }

    @Test void populationWeightsAgreeWithRepeatedIndividualRows() {
        var q = challenging();
        var expanded = new double[q.length][6][];
        int[] weights = {2,3,1};
        for (int r = 0; r < q.length; r++) {
            int pos = 0;
            for (int i = 0; i < weights.length; i++) {
                for (int j = 0; j < weights[i]; j++) expanded[r][pos++] = q[r][i];
            }
        }
        for (Metric metric : Metric.values()) for (Method method : Method.values()) {
            var weighted = ClumppAlignment.align(q, method, metric, 1, 0, weights);
            var individual = ClumppAlignment.align(expanded, method, metric, 1, 0);
            assertEquals(weighted.score(), individual.score(), EPS);
            for (int r = 0; r < q.length; r++) assertArrayEquals(weighted.permutations()[r], individual.permutations()[r]);
        }
    }

    @Test void explicitAndRandomRunOrdersPreserveTheFirstInputLabels() {
        var q = challenging();
        var reversed = ClumppAlignment.align(q, Method.GREEDY, Metric.G_PRIME, new int[][]{{2,1,0}});
        assertArrayEquals(new int[]{2,1,0}, reversed.runOrder());
        assertArrayEquals(new int[]{0,1,2}, reversed.permutations()[0]);
        assertArrayEquals(q[0][0], reversed.aligned()[0][0], EPS);
        var a = ClumppAlignment.align(q, Method.LARGE_K_GREEDY, Metric.G_PRIME, 13, 42);
        var b = ClumppAlignment.align(q, Method.LARGE_K_GREEDY, Metric.G_PRIME, 13, 42);
        assertEquals(a.score(), b.score());
        assertArrayEquals(a.runOrder(), b.runOrder());
        assertEquals(13, a.ordersTested());
    }

    @Test void invalidRowsUniformGAndNonrepresentableSearchSizesHaveExplicitFailures() {
        var q = challenging();
        assertThrows(IllegalArgumentException.class, () -> ClumppAlignment.align(q, Method.GREEDY, Metric.G, new int[][]{{0,0,2}}));
        assertThrows(IllegalArgumentException.class, () -> ClumppAlignment.align(q, Method.GREEDY, Metric.G, 1, 0, new int[]{1,0,2}));
        for (double value : new double[]{Double.NaN, Double.POSITIVE_INFINITY, -1, 2}) {
            q[1][2][0] = value;
            assertThrows(IllegalArgumentException.class, () -> ClumppAlignment.align(q, Method.GREEDY, Metric.G_PRIME, 1, 0));
        }
        double[][][] empty = {{{0,0}},{{.2,.8}}};
        assertThrows(IllegalArgumentException.class, () -> ClumppAlignment.align(empty, Method.GREEDY, Metric.G_PRIME, 1, 0));
        double[][][] uniform = {{{.1,.1,.1}},{{1,0,0}}};
        assertThrows(IllegalArgumentException.class, () -> ClumppAlignment.align(uniform, Method.FULL_SEARCH, Metric.G, 1, 0));
        assertTrue(Double.isFinite(ClumppAlignment.align(uniform, Method.FULL_SEARCH, Metric.G_PRIME, 1, 0).score()));
        double[][][] singleCluster = {{{1}},{{1}}};
        assertEquals(1, ClumppAlignment.align(singleCluster, Method.FULL_SEARCH, Metric.G_PRIME, 1, 0).score());
        double[][][] enormous = new double[7][1][10];
        for (double[][] run : enormous) run[0][0] = 1;
        assertTrue(assertThrows(IllegalArgumentException.class, () ->
                ClumppAlignment.align(enormous, Method.FULL_SEARCH, Metric.G_PRIME, 1, 0)).getMessage().contains("large-k-greedy"));
    }
}
