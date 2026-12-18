/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.Random;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class ShimaoParsimonyTest {
    @Test void threeSamplesFiveStatesSingletonsAndMissingData() {
        int[][] x = {{0, 2, -1, 4, 0, 4}, {1, 2, -1, 4, 1, -1}, {2, 2, -1, 0, -1, 3}};
        var fit = checked(x);
        assertTrue(fit.exhaustive());
        assertEquals(5, fit.score());
        assertArrayEquals(new int[]{2, 0, 0, 1, 1, 1}, fit.steps());
    }

    @Test void compatibleSplitOutweighsIncompatibleSplitAndMissingTipCanFitEitherSide() {
        int[][] x = {{0, 1, 4, 0}, {0, 1, 0, 1}, {4, 3, 4, 2}, {4, 3, 0, 3}, {-1, -1, -1, 4}};
        var fit = checked(x);
        assertEquals(8, fit.score());
        assertArrayEquals(new int[]{1, 1, 2, 4}, fit.steps());
    }

    @Test void exhaustiveEnumerationCorrectsGreedyChoice() {
        int[][] x = {{0,1,1,1,0,0}, {1,0,1,1,1,1}, {0,1,0,0,1,0}, {0,1,1,1,0,1}, {1,1,1,0,0,1}};
        var fit = checked(x);
        assertTrue(fit.exhaustive());
        assertEquals(9, fit.initialScore());
        assertEquals(8, fit.score());
        assertEquals(0, fit.improvements());
        assertEquals(bruteFive(x), fit.score());
    }

    @Test void multistateExhaustiveSearchMatchesAllFiveLeafLabelAssignments() {
        var rng = new Random(381);
        for (int trial = 0; trial < 18; trial++) {
            int[][] x = new int[5][13];
            for (int[] row : x) for (int j = 0; j < row.length; j++) row[j] = rng.nextInt(3 + trial % 4) - 1;
            var fit = checked(x);
            assertEquals(bruteFive(x), fit.score(), "trial " + trial);
        }
    }

    @Test void eightLeafBoundaryAndInputPreservation() {
        int[][] x = {{0,0,0,0,0,1}, {1,0,1,1,1,0}, {1,0,0,0,0,0}, {1,0,0,1,1,1},
                     {1,0,1,0,0,0}, {0,1,1,1,1,1}, {1,1,0,1,0,1}, {1,1,0,0,1,0}};
        int[][] before = copy(x);
        var fit = checked(x);
        assertTrue(fit.exhaustive());
        assertTrue(Arrays.deepEquals(before, x));
        assertEquals(13, fit.initialScore());
        assertTrue(fit.score() <= 12);
        assertLocalOptimum(x, fit);
    }

    @Test void interchangeImprovesAndStopsAtLocalOptimum() {
        int[][] x = {{0,1,1,0,0,1}, {0,0,1,1,0,1}, {0,0,1,1,0,1}, {0,1,1,1,0,0}, {1,0,1,1,0,0},
                     {1,1,1,0,0,0}, {0,0,0,1,1,0}, {1,1,1,0,0,0}, {0,0,0,1,1,1}};
        var fit = checked(x);
        assertFalse(fit.exhaustive());
        assertEquals(10, fit.initialScore());
        assertTrue(fit.score() <= 9);
        assertTrue(fit.improvements() > 0);
        assertLocalOptimum(x, fit);
    }

    @Test void missingAndMultistateNeighborhoodsAgreeWithIndependentDynamicProgram() {
        var rng = new Random(7);
        int[][] x = new int[14][41];
        for (int[] row : x) for (int j = 0; j < row.length; j++) row[j] = rng.nextInt(6) - 1;
        Arrays.fill(x[5], -1);
        var fit = checked(x);
        assertLocalOptimum(x, fit);
        assertTrue(Arrays.deepEquals(fit.neighbors(), checked(x).neighbors()));
    }

    @Test void uninformativeTiesAreStableAtSampleLimit() {
        int[][] x = new int[256][2];
        for (int[] row : x) row[0] = -1;
        x[25][1] = 2;
        var fit = checked(x);
        assertFalse(fit.exhaustive());
        assertEquals(1, fit.score());
        assertEquals(0, fit.improvements());
        assertTrue(Arrays.deepEquals(fit.neighbors(), checked(x).neighbors()));
    }

    @Test void invalidDimensionsAndCodesAreRejected() {
        assertThrows(IllegalArgumentException.class, () -> ShimaoParsimony.fit(null));
        for (int[][] x : new int[][][]{new int[2][1], new int[257][1], new int[3][0], new int[3][16570],
                {null, {1}, {2}}, {{0}, null, {2}}, {{0}, {1}, {2,3}}, {{0}, {-2}, {2}}, {{5}, {2}, {3}}})
            assertThrows(IllegalArgumentException.class, () -> ShimaoParsimony.fit(x));
        int[][] x = new int[3][16569];
        x[0][16568] = 4;
        assertEquals(1, ShimaoParsimony.fit(x).steps()[16568]);
    }

    private static ShimaoParsimony.Result checked(int[][] calls) {
        var fit = ShimaoParsimony.fit(calls);
        int[][] g = fit.neighbors();
        assertEquals(2 * calls.length - 2, g.length);
        boolean[] seen = new boolean[g.length];
        visit(g, 0, -1, seen, calls.length);
        for (boolean present : seen) assertTrue(present);
        int[] reference = sankoff(g, calls);
        assertArrayEquals(reference, fit.steps());
        assertEquals(Arrays.stream(reference).sum(), fit.score());
        assertTrue(fit.initialScore() - fit.score() >= fit.improvements());
        return fit;
    }

    private static void visit(int[][] g, int v, int parent, boolean[] seen, int leaves) {
        assertFalse(seen[v]);
        seen[v] = true;
        assertEquals(v < leaves ? 1 : 3, g[v].length);
        assertEquals(g[v].length, Arrays.stream(g[v]).distinct().count());
        for (int w : g[v]) if (w != parent) {
            assertTrue(Arrays.stream(g[w]).anyMatch(i -> i == v));
            visit(g, w, v, seen, leaves);
        }
    }

    // Every five-leaf unrooted topology has two cherries and one central tip.
    // Enumerate all 15 trees and all 125 internal labelings per character.
    private static int bruteFive(int[][] x) {
        int best = Integer.MAX_VALUE;
        for (int middle = 0; middle < 5; middle++) {
            int[] rest = new int[4];
            for (int i = 0, k = 0; i < 5; i++) if (i != middle) rest[k++] = i;
            for (int p = 1; p <= 3; p++) {
                int total = 0;
                for (int j = 0; j < x[0].length; j++) {
                    int min = Integer.MAX_VALUE;
                    for (int a = 0; a < 5; a++) for (int b = 0; b < 5; b++) for (int c = 0; c < 5; c++) {
                        int trial = diff(x[middle][j], c) + diff(a, c) + diff(b, c);
                        for (int k = 0; k < 4; k++)
                            trial += diff(x[rest[k]][j], k == 0 || k == p ? a : b);
                        min = Math.min(min, trial);
                    }
                    total += min;
                }
                best = Math.min(best, total);
            }
        }
        return best;
    }

    private static int diff(int observation, int state) {
        return observation < 0 || observation == state ? 0 : 1;
    }

    // Independent five-state Sankoff dynamic program rooted at an internal vertex.
    private static int[] sankoff(int[][] g, int[][] x) {
        int[] steps = new int[x[0].length];
        for (int j = 0; j < steps.length; j++)
            steps[j] = Arrays.stream(conditioned(g, x, j, x.length, -1)).min().orElseThrow();
        return steps;
    }

    private static int[] conditioned(int[][] g, int[][] x, int j, int v, int parent) {
        int[] costs = new int[5];
        if (v < x.length) {
            for (int k = 0; k < 5; k++) if (diff(x[v][j], k) > 0) costs[k] = 1000;
        } else for (int w : g[v]) if (w != parent) {
            int[] child = conditioned(g, x, j, w, v);
            for (int k = 0; k < 5; k++) {
                int least = Integer.MAX_VALUE;
                for (int t = 0; t < 5; t++) least = Math.min(least, child[t] + diff(t, k));
                costs[k] += least;
            }
        }
        return costs;
    }

    private static void assertLocalOptimum(int[][] x, ShimaoParsimony.Result fit) {
        int[][] g = fit.neighbors();
        int tried = 0;
        for (int u = x.length; u < g.length; u++) for (int v : g[u]) if (v > u) {
            int a = g[u][0] == v ? g[u][1] : g[u][0];
            for (int b : g[v]) if (b != u) {
                int[][] alt = copy(g);
                replace(alt[u], a, b);
                replace(alt[v], b, a);
                replace(alt[a], u, v);
                replace(alt[b], v, u);
                assertTrue(Arrays.stream(sankoff(alt, x)).sum() >= fit.score());
                tried++;
            }
        }
        assertEquals(2 * (x.length - 3), tried);
    }

    private static int[][] copy(int[][] x) {
        return Arrays.stream(x).map(int[]::clone).toArray(int[][]::new);
    }

    private static void replace(int[] row, int before, int after) {
        for (int k = 0; k < row.length; k++) if (row[k] == before) {
            row[k] = after;
            return;
        }
        fail("Expected reciprocal edge");
    }
}
