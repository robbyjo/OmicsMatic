/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Objects;
import java.util.TreeSet;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class ShimaoLabelsTest {
    private static final int[][] TRIPLE = {{3}, {3}, {3}, {0, 1, 2}};
    private static final int[][] QUARTET = {{4}, {4}, {5}, {5}, {0, 1, 5}, {2, 3, 4}};
    private static final int[][] FIVE = {{5}, {5}, {6}, {7}, {7}, {0, 1, 6}, {5, 2, 7}, {3, 4, 6}};

    @Test void missingTipRetainsBothOptimaAndLiteralPunctuation() {
        var result = ShimaoLabels.review(TRIPLE, new String[]{"R+16189", "R#", null});
        assertEquals(1, result.changes());
        assertEquals(List.of(
                new ShimaoLabels.Tip(0, List.of("R#"), -1, 0),
                new ShimaoLabels.Tip(1, List.of("R+16189"), -1, 0),
                new ShimaoLabels.Tip(2, List.of("R#", "R+16189"), -1, 0)), result.tips());
        assertEquals(List.of(
                new ShimaoLabels.Group("R#", 1, 1, 0),
                new ShimaoLabels.Group("R+16189", 1, 1, 0)), result.groups());
    }

    @Test void crossedPairsCostOneExtraStepWhenRestored() {
        var result = ShimaoLabels.review(QUARTET, new String[]{"B4", "B4a", "B4", "B4a"});
        assertEquals(2, result.changes());
        assertEquals(List.of(new ShimaoLabels.Group("B4", 2, 2, 1),
                new ShimaoLabels.Group("B4a", 2, 2, 1)), result.groups());
        for (var tip : result.tips()) {
            assertEquals(1, tip.penalty());
            assertEquals(1, tip.otherCopies());
            assertEquals(List.of(tip.index() % 2 == 0 ? "B4a" : "B4"), tip.optimal());
        }
    }

    @Test void literalGroupsCanShareAPrefixWithoutBeingMerged() {
        String[] labels = {"B4m", "B4m", "B4m*", "B4m*"};
        var result = ShimaoLabels.review(QUARTET, labels);
        assertEquals(1, result.changes());
        for (var tip : result.tips()) {
            assertEquals(0, tip.penalty());
            assertEquals(1, tip.otherCopies());
            assertTrue(tip.optimal().contains(labels[tip.index()]));
        }
        assertEquals(List.of(new ShimaoLabels.Group("B4m", 2, 1, 0),
                new ShimaoLabels.Group("B4m*", 2, 1, 0)), result.groups());
    }

    @Test void noObservedAlternativeDoesNotInventALabel() {
        var empty = ShimaoLabels.review(TRIPLE, new String[3]);
        assertEquals(0, empty.changes());
        assertTrue(empty.groups().isEmpty());
        assertTrue(empty.tips().stream().allMatch(t -> t.optimal().isEmpty() && t.penalty() == -1));
        var one = ShimaoLabels.review(TRIPLE, new String[]{null, "R", null});
        assertEquals(List.of(), one.tips().get(1).optimal());
        assertEquals(List.of("R"), one.tips().get(0).optimal());
        assertEquals(List.of(new ShimaoLabels.Group("R", 1, 0, 0)), one.groups());
    }

    @Test void splitRequiresAnActualEdgeEvenForOneConstantGroup() {
        var result = ShimaoLabels.review(QUARTET, new String[]{"A", "A", "A", "A"});
        assertEquals(0, result.changes());
        assertEquals(List.of(new ShimaoLabels.Group("A", 4, 0, 1)), result.groups());
        assertEquals(new ShimaoLabels.Tip(3, List.of("A"), 0, 3), result.tips().get(3));
    }

    @Test void supportsMoreThanOneMachineWordOfTiedStates() {
        int n = 70;
        int[][] tree = new int[2 * n - 2][];
        tree[0] = new int[]{n};
        tree[n - 1] = new int[]{tree.length - 1};
        for (int i = 1; i < n - 1; i++) {
            int node = n + i - 1;
            tree[i] = new int[]{node};
            tree[node] = new int[]{i == 1 ? 0 : node - 1, i, i == n - 2 ? n - 1 : node + 1};
        }
        String[] labels = new String[n];
        Arrays.setAll(labels, i -> "G" + i);
        var result = ShimaoLabels.review(tree, labels);
        assertEquals(n - 1, result.changes());
        assertEquals(n, result.groups().size());
        for (var tip : result.tips()) {
            var others = new TreeSet<>(Arrays.asList(labels));
            others.remove(labels[tip.index()]);
            assertEquals(List.copyOf(others), tip.optimal());
            assertEquals(-1, tip.penalty());
        }
    }

    @Test void invalidTreeCannotBeScored() {
        String[] labels = {"A", "B", "A", "B"};
        assertThrows(IllegalArgumentException.class, () -> ShimaoLabels.review(null, labels));
        assertThrows(IllegalArgumentException.class, () -> ShimaoLabels.review(TRIPLE, null));
        assertThrows(IllegalArgumentException.class, () -> ShimaoLabels.review(TRIPLE, labels));
        assertThrows(IllegalArgumentException.class, () -> ShimaoLabels.review(
                new int[][]{{4}, {4}, {5}, {5}, {0, 1}, {2, 3, 4}}, labels));
        assertThrows(IllegalArgumentException.class, () -> ShimaoLabels.review(
                new int[][]{{4}, {5}, {5}, {5}, {0, 1, 5}, {2, 3, 4}}, labels));
        assertThrows(IllegalArgumentException.class, () -> ShimaoLabels.review(
                new int[][]{{4}, {4}, {5}, {5}, {0, 0, 5}, {2, 3, 4}}, labels));
        assertThrows(IllegalArgumentException.class, () -> ShimaoLabels.review(
                new int[][]{{1}, {0}, {5}, {4}, {3, 5, 5}, {2, 4, 4}}, labels));
        assertThrows(IllegalArgumentException.class, () -> ShimaoLabels.review(
                new int[][]{{-1}, {4}, {5}, {5}, {0, 1, 5}, {2, 3, 4}}, labels));
    }

    // Independent oracle for ((0,1),2,(3,4)). Enumerate the three internal
    // node labels. Unknown leaves can always equal their neighbor for free.
    private static int minimum(String[] x) {
        var states = new TreeSet<String>();
        for (String label : x) if (label != null) states.add(label);
        if (states.isEmpty()) return 0;
        int best = Integer.MAX_VALUE;
        for (String a : states) for (String b : states) for (String c : states) {
            int steps = cost(x[0], a) + cost(x[1], a) + cost(x[2], b) + cost(x[3], c)
                    + cost(x[4], c) + cost(a, b) + cost(b, c);
            best = Math.min(best, steps);
        }
        return best;
    }

    private static int cost(String x, String y) {
        return x == null || x.equals(y) ? 0 : 1;
    }

    private static int splitError(String[] x, String group) {
        int best = x.length;
        for (int edge : new int[]{1, 2, 4, 8, 16, 3, 24}) {
            for (int mask : new int[]{edge, ~edge}) {
                int errors = 0;
                for (int i = 0; i < x.length; i++) {
                    if (x[i] != null && group.equals(x[i]) != ((mask & (1 << i)) != 0)) errors++;
                }
                best = Math.min(best, errors);
            }
        }
        return best;
    }

    private static ShimaoLabels.Tip referenceTip(String[] labels, int index) {
        String[] x = labels.clone();
        x[index] = null;
        var choices = new TreeSet<String>();
        int copies = 0;
        for (String other : x) {
            if (other == null) continue;
            choices.add(other);
            if (other.equals(labels[index])) copies++;
        }
        int masked = minimum(x);
        var optimal = new ArrayList<String>();
        for (String choice : choices) {
            x[index] = choice;
            if (minimum(x) == masked) optimal.add(choice);
        }
        return new ShimaoLabels.Tip(index, optimal, copies == 0 ? -1 : minimum(labels) - masked, copies);
    }

    @Test void everyFiveTipAssignmentAgreesWithExhaustiveInternalStateSearch() {
        String[] choices = {null, "B", "A", "C"};
        for (int code = 0; code < 1024; code++) {
            String[] labels = new String[5];
            for (int i = 0; i < 5; i++) labels[i] = choices[(code >> (2 * i)) & 3];
            var tips = new ArrayList<ShimaoLabels.Tip>();
            for (int i = 0; i < 5; i++) tips.add(referenceTip(labels, i));
            var groups = new ArrayList<ShimaoLabels.Group>();
            for (String group : Arrays.stream(labels).filter(Objects::nonNull).distinct().sorted().toList()) {
                String[] binary = new String[5];
                int size = 0;
                for (int i = 0; i < 5; i++) {
                    if (labels[i] == null) continue;
                    binary[i] = group.equals(labels[i]) ? "1" : "0";
                    if (group.equals(labels[i])) size++;
                }
                groups.add(new ShimaoLabels.Group(group, size, minimum(binary), splitError(labels, group)));
            }
            assertEquals(new ShimaoLabels.Review(minimum(labels), tips, groups),
                    ShimaoLabels.review(FIVE, labels), Arrays.toString(labels));
        }
    }
}
