/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.ForestResampling.plan;

class ForestResamplingTest {
    private static final List<String> CLASSES =
            List.of("B","A","A","B","A","B","A","A","B","A","A","A","B");

    private static List<String> numbers(int n) {
        return IntStream.rangeClosed(1, n).mapToObj(Integer::toString).toList();
    }

    @Test void finalModelUsesAllRowsAndOneBasedImmutablePredictors() throws IOException {
        var result = plan(CLASSES, true, 3, 3, "none", 0, 1, 0, 5);
        assertEquals(1, result.size());
        var full = result.get(0);
        assertEquals(0, full.run());
        assertTrue(full.seed() > 0);
        assertTrue(full.test().isEmpty());
        assertEquals(List.of(1,2,3), full.predictors());
        assertThrows(UnsupportedOperationException.class, () -> full.test().add(1));
        assertThrows(UnsupportedOperationException.class, () -> full.predictors().remove(0));
        assertThrows(UnsupportedOperationException.class, () -> result.add(full));
    }

    @Test void repeatedCvPartitionsRowsExactlyOnceAndBalancesClasses() throws IOException {
        var result = plan(CLASSES, true, 11, 4, "cv", 3, 4, 0, 7);
        assertEquals(13, result.size());
        for (int repeat = 0; repeat < 4; repeat++) {
            var seen = new HashSet<Integer>();
            for (int fold = 1; fold <= 3; fold++) {
                int run = repeat * 3 + fold;
                var split = result.get(run);
                assertEquals(run, split.run());
                assertTrue(split.seed() > 0);
                var test = split.test();
                assertEquals(test.stream().sorted().toList(), test);
                assertTrue(test.size() == 4 || test.size() == 5);
                long b = test.stream().filter(i -> CLASSES.get(i - 1).equals("B")).count();
                assertTrue(b == 1 || b == 2);
                assertTrue(test.size() - b == 2 || test.size() - b == 3);
                for (int row : test) assertTrue(seen.add(row), "Repeated test row in one CV cycle");
                var train = IntStream.rangeClosed(1, CLASSES.size()).boxed().filter(i -> !test.contains(i)).toList();
                assertTrue(Collections.disjoint(train, test));
                assertEquals(CLASSES.size(), train.size() + test.size());
            }
            assertEquals(CLASSES.size(), seen.size());
        }
        assertNotEquals(result.get(1).test(), result.get(4).test());
    }

    @Test void holdoutFloorsPerClassAndKeepsBothClassesInBothSets() throws IOException {
        var result = plan(CLASSES, true, 6, 4, "holdout", 0, 5, .7, 23);
        assertEquals(6, result.size());
        for (var split : result.subList(1, result.size())) {
            assertEquals(5, split.test().size());
            assertEquals(5, new HashSet<>(split.test()).size());
            assertEquals(2, split.test().stream().filter(i -> CLASSES.get(i - 1).equals("B")).count());
        }
    }

    @Test void decimalFractionUsesCorrectIntegerBoundary() throws IOException {
        var result = plan(numbers(100), false, 3, 3, "holdout", 0, 1, .58, 3);
        assertEquals(42, result.get(1).test().size());
    }

    @Test void regressionFoldsCoverEveryRowWithUnevenSizes() throws IOException {
        var result = plan(numbers(14), false, 2, 2, "cv", 4, 1, 0, 2);
        assertEquals(5, result.size());
        assertEquals(List.of(3,3,4,4), result.stream().skip(1).map(s -> s.test().size()).sorted().toList());
        assertEquals(IntStream.rangeClosed(1,14).boxed().toList(),
                result.stream().flatMap(s -> s.test().stream()).sorted().toList());
    }

    @Test void orderedTenfoldUsesRightClosedBoundaries() throws IOException {
        var result = plan(numbers(21), false, 5, 5, "ordered", 10, 1, 0, 1);
        assertEquals(11, result.size());
        assertEquals(List.of(1,2,3), result.get(1).test());
        for (int k = 2; k <= 10; k++) {
            assertEquals(List.of(2*k, 2*k+1), result.get(k).test());
        }
    }

    @Test void orderedNonintegralBoundariesRespectOriginalPositions() throws IOException {
        var result = plan(numbers(12), false, 2, 2, "ordered", 5, 1, 0, 17);
        assertEquals(List.of(List.of(1,2,3), List.of(4,5), List.of(6,7), List.of(8,9), List.of(10,11,12)),
                result.stream().skip(1).map(ForestResampling.Split::test).toList());
    }

    @Test void orderedRequiresClassesInTrainingOnlyAndASingleRepeat() throws IOException {
        var y = List.of("A","A","B","B","A","B");
        var result = plan(y, true, 1, 1, "ordered", 3, 1, 0, 5);
        assertEquals(List.of(1,2), result.get(1).test());
        assertEquals(List.of(3,4), result.get(2).test());
        assertEquals(List.of(5,6), result.get(3).test());
        assertThrows(IOException.class, () -> plan(List.of("A","A","B","B","B","B"), true, 1, 1,
                "ordered", 3, 1, 0, 5));
        assertThrows(IOException.class, () -> plan(y, true, 1, 1, "ordered", 3, 2, 0, 5));
    }

    @Test void independentRandomStreamsReproduceRowsAndSeedsAcrossFeatureCounts() throws IOException {
        var a = plan(numbers(40), false, 47, 11, "holdout", 0, 4, .7, 73);
        var b = plan(numbers(40), false, 47, 47, "holdout", 0, 4, .7, 73);
        var c = plan(numbers(40), false, 47, 11, "holdout", 0, 4, .7, 74);
        assertEquals(a, plan(numbers(40), false, 47, 11, "holdout", 0, 4, .7, 73));
        assertNotEquals(a.get(1).test(), c.get(1).test());
        assertNotEquals(a.get(0).predictors(), c.get(0).predictors());
        assertNotEquals(a.get(0).predictors(), a.get(1).predictors());
        for (int i = 0; i < a.size(); i++) {
            assertEquals(a.get(i).test(), b.get(i).test());
            assertEquals(a.get(i).seed(), b.get(i).seed());
            var predictors = a.get(i).predictors();
            assertEquals(11, predictors.size());
            assertEquals(predictors, predictors.stream().distinct().sorted().toList());
            assertTrue(predictors.get(0) > 0 && predictors.get(10) <= 47);
        }
    }

    @Test void rejectsMissingClassesAndDegenerateTrainingSubsets() {
        assertThrows(IOException.class, () -> plan(CLASSES, true, 2, 2, "cv", 6, 1, 0, 1));
        assertThrows(IOException.class, () -> plan(CLASSES, true, 2, 2, "holdout", 0, 1, .15, 1));
        assertThrows(IOException.class, () -> plan(List.of("A","A","A"), true, 2, 2, "none", 0, 1, 0, 1));
        assertThrows(IOException.class, () -> plan(numbers(3), false, 2, 2, "cv", 2, 1, 0, 1));
        assertThrows(IOException.class, () -> plan(numbers(5), false, 2, 2, "holdout", 0, 1, .2, 1));
        assertThrows(IOException.class, () -> plan(List.of("1","1.0","1.00","2"), false, 2, 2,
                "cv", 2, 1, 0, 1));
        assertThrows(IOException.class, () -> plan(List.of("0","-0.0","0.0"), false, 2, 2,
                "none", 0, 1, 0, 1));
    }

    @Test void rejectsInvalidRequestsBeforeFitting() {
        for (double p : new double[]{-1, 0, 1, 2, Double.NaN, Double.POSITIVE_INFINITY}) {
            assertThrows(IOException.class, () -> plan(CLASSES, true, 5, 3, "holdout", 0, 1, p, 3));
        }
        for (int folds : new int[]{0, 1, 14}) {
            assertThrows(IOException.class, () -> plan(CLASSES, true, 5, 3, "cv", folds, 1, 0, 3));
        }
        assertThrows(IOException.class, () -> plan(CLASSES, true, 5, 0, "none", 0, 1, 0, 3));
        assertThrows(IOException.class, () -> plan(CLASSES, true, 5, 6, "none", 0, 1, 0, 3));
        assertThrows(IOException.class, () -> plan(CLASSES, true, 5, 3, "invalid", 0, 1, 0, 3));
        assertThrows(IOException.class, () -> plan(CLASSES, true, 5, 3, "cv", 2, 0, 0, 3));
        assertThrows(IOException.class, () -> plan(CLASSES, true, 5, 3, "cv", 2, Integer.MAX_VALUE, 0, 3));
        for (String invalid : new String[]{"", "NaN", "Infinity", "text"}) {
            assertThrows(IOException.class, () -> plan(List.of("1",invalid,"3"), false, 1, 1, "none", 0, 1, 0, 3));
        }
    }
}
