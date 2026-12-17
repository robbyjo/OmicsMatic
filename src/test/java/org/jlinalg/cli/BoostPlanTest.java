/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.BoostPlan.balanced;
import static org.jlinalg.cli.BoostPlan.holdout;
import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.Set;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class BoostPlanTest {
    private static int[] labels(int... counts) {
        return IntStream.range(0, counts.length)
                .flatMap(c -> IntStream.range(0, counts[c]).map(i -> c)).toArray();
    }

    private static Set<Integer> positions(int[] rows, int size) {
        var seen = new HashSet<Integer>();
        for (int row : rows) {
            assertTrue(row >= 0 && row < size);
            assertTrue(seen.add(row), "Duplicate row " + row);
        }
        assertArrayEquals(Arrays.stream(rows).sorted().toArray(), rows);
        return seen;
    }

    @Test void unevenFoldsReuseCasesAndPartitionDistinctControls() throws IOException {
        int[] y = labels(39, 11);
        int[] original = y.clone();
        var plan = balanced(y, 1, 3, 4, 3, 553);
        assertEquals(36, plan.size());
        int index = 0;
        var samples = new HashSet<Set<Integer>>();
        for (int repeat = 1; repeat <= 4; repeat++) {
            var tested = new HashSet<Integer>();
            var selected = new HashSet<Integer>();
            for (int fold = 1; fold <= 3; fold++) {
                int held = fold == 3 ? 3 : 4;
                int[] test = plan.get(index).test();
                var heldRows = positions(test, y.length);
                assertEquals(held * 4, heldRows.size());
                assertEquals(held, heldRows.stream().filter(i -> y[i] == 1).count());
                assertTrue(Collections.disjoint(tested, heldRows));
                tested.addAll(heldRows);
                var remainingControls = new HashSet<Integer>();
                for (int member = 1; member <= 3; member++) {
                    var split = plan.get(index++);
                    assertEquals(repeat, split.repeat());
                    assertEquals(fold, split.fold());
                    assertEquals(member, split.member());
                    assertArrayEquals(test, split.test());
                    var train = positions(split.train(), y.length);
                    assertTrue(Collections.disjoint(train, heldRows));
                    assertEquals(2 * (11 - held), train.size());
                    assertEquals(11 - held, train.stream().filter(i -> y[i] == 1).count());
                    for (int row : train) {
                        if (y[row] == 0) assertTrue(remainingControls.add(row), "Control reused by another member");
                    }
                    selected.addAll(train);
                }
                selected.addAll(heldRows);
            }
            assertEquals(44, tested.size());
            assertEquals(tested, selected);
            samples.add(tested);
        }
        assertTrue(samples.size() > 1);
        assertArrayEquals(original, y);
    }

    @Test void positiveZeroAndOneMemberCanUseAllControls() throws IOException {
        int[] y = {1, 0, 1, 0, 0, 1};
        var plan = balanced(y, 0, 3, 1, 1, 27);
        assertEquals(3, plan.size());
        for (var split : plan) {
            assertEquals(4, split.train().length);
            assertEquals(2, split.test().length);
            assertTrue(Collections.disjoint(positions(split.train(), 6), positions(split.test(), 6)));
            assertNotEquals(y[split.test()[0]], y[split.test()[1]]);
        }
    }

    @Test void repeatingTheSeedKeepsEveryAssignmentStable() throws IOException {
        var y = labels(12, 53);
        var first = balanced(y, 0, 5, 2, 4, Long.MIN_VALUE);
        var second = balanced(y, 0, 5, 2, 4, Long.MIN_VALUE);
        var other = balanced(y, 0, 5, 2, 4, Long.MAX_VALUE);
        for (int i = 0; i < first.size(); i++) {
            assertArrayEquals(first.get(i).train(), second.get(i).train());
            assertArrayEquals(first.get(i).test(), second.get(i).test());
        }
        assertFalse(Arrays.equals(first.get(0).test(), other.get(0).test()));
        assertThrows(UnsupportedOperationException.class, first::clear);
        first.get(0).test()[0] = -1;
        first.get(0).train()[0] = -1;
        assertArrayEquals(first.get(0).test(), second.get(0).test());
        assertArrayEquals(first.get(0).train(), second.get(0).train());
    }

    @Test void multiclassHoldoutRoundsUpOnceAndAllocatesProportionally() throws IOException {
        int[] y = labels(7, 13, 9);
        var plan = holdout(y, .2, 73);
        assertEquals(1, plan.size());
        var split = plan.get(0);
        assertEquals(1, split.repeat());
        assertEquals(1, split.fold());
        assertEquals(1, split.member());
        assertEquals(23, split.train().length);
        assertEquals(6, split.test().length);
        int[] counts = new int[3];
        for (int row : split.test()) counts[y[row]]++;
        assertArrayEquals(new int[]{1, 3, 2}, counts);
        assertTrue(Collections.disjoint(positions(split.train(), y.length), positions(split.test(), y.length)));
        assertArrayEquals(split.test(), holdout(y, .2, 73).get(0).test());
        assertFalse(Arrays.equals(split.test(), holdout(y, .2, 74).get(0).test()));
        assertEquals(7, holdout(labels(50, 50), .07, 4).get(0).test().length);
    }

    @Test void rareClassesRemainInBothSetsIncludingExtremeFractions() throws IOException {
        int[] y = labels(2, 2, 2, 94);
        for (double fraction : new double[]{.001, .04, .05, .5, .95, .999}) {
            var split = holdout(y, fraction, 8).get(0);
            assertEquals(4, Arrays.stream(split.test()).map(i -> y[i]).distinct().count());
            assertEquals(4, Arrays.stream(split.train()).map(i -> y[i]).distinct().count());
            assertEquals(Math.max(4, Math.min(96, (int) Math.round(fraction * 100))), split.test().length);
        }
        int[] y32 = IntStream.range(0, 64).map(i -> i % 32).toArray();
        assertEquals(32, holdout(y32, .2, 11).get(0).test().length);
    }

    @Test void rejectsInvalidClassesAndFractions() {
        for (int[] y : new int[][]{null, {}, {0, 0, 1}, {1, 1, 1, 1}, {0, 0, 0, 1}, {0, 2, 0, 2},
                {0, 1, 0, 1, -1}, {0, 1, 0, 1, 32}}) {
            assertThrows(IOException.class, () -> holdout(y, .2, 8));
            assertThrows(IOException.class, () -> balanced(y, 0, 2, 1, 1, 8));
        }
        for (double f : new double[]{-1, 0, 1, 2, Double.NaN, Double.POSITIVE_INFINITY})
            assertThrows(IOException.class, () -> holdout(labels(5, 7), f, 0));
        assertThrows(IOException.class, () -> balanced(labels(4, 4, 4), 0, 2, 1, 1, 8));
    }

    @Test void rejectsImpossibleOrOversizedPlansBeforeAllocation() {
        int[] y = labels(5, 14);
        for (int p : new int[]{-1, 2}) assertThrows(IOException.class, () -> balanced(y, p, 2, 1, 1, 8));
        for (int f : new int[]{0, 1, 6}) assertThrows(IOException.class, () -> balanced(y, 0, f, 1, 1, 8));
        for (int r : new int[]{-1, 0, 3, Integer.MAX_VALUE})
            assertThrows(IOException.class, () -> balanced(y, 0, 5, 1, r, 8));
        for (int repeats : new int[]{-1, 0, 1001, Integer.MAX_VALUE})
            assertThrows(IOException.class, () -> balanced(y, 0, 5, repeats, 2, 8));
        var ex = assertThrows(IOException.class, () -> balanced(labels(5000, 5000), 1, 5, 2000, 1, 8));
        assertTrue(ex.getMessage().contains("indices"));
    }
}
