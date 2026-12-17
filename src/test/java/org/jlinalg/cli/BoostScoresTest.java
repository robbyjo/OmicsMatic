/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.BoostScores.*;
import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.util.Arrays;
import java.util.Collections;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.Test;

class BoostScoresTest {
    private static final double EPS = 1e-15;

    private static void checkLine(Line line, String label, double p, double r, double f, int support) {
        assertEquals(label, line.label());
        assertEquals(p, line.precision(), EPS);
        assertEquals(r, line.recall(), EPS);
        assertEquals(f, line.f1(), EPS);
        assertEquals(support, line.support());
    }

    @Test void binaryReportCountsThresholdTiesAsC1ButRanksTiesTogether() throws IOException {
        int[] y = {0, 1, 0, 1, 0};
        double[][] p = {{.8, .2}, {.5, .5}, {.5, .5}, {.3, .7}, {.5, .5}};
        Report report = evaluate(y, p, 1);
        assertEquals(4, report.lines().size());
        checkLine(report.lines().get(0), "C1", .75, 1, 6.0 / 7, 3);
        checkLine(report.lines().get(1), "C2", 1, .5, 2.0 / 3, 2);
        checkLine(report.lines().get(2), "macro avg", .875, .75, 16.0 / 21, 5);
        checkLine(report.lines().get(3), "weighted avg", .85, .8, 82.0 / 105, 5);
        var m = report.metrics();
        assertEquals(10, m.size());
        assertEquals(.8, m.get("accuracy"), EPS);
        assertEquals(16.0 / 21, m.get("macro_f1"), EPS);
        assertEquals(82.0 / 105, m.get("weighted_f1"), EPS);
        assertEquals(5.0 / 6, m.get("roc_auc"), EPS);
        assertEquals(.75, m.get("average_precision"), EPS);
        assertEquals(1, m.get("precision"), EPS);
        assertEquals(.5, m.get("recall"), EPS);
        assertEquals(2.0 / 3, m.get("f1"), EPS);
        assertEquals(1, m.get("specificity"), EPS);
        assertEquals(.75, m.get("balanced_accuracy"), EPS);
        assertArrayEquals(new int[]{0, 1, 0, 1, 0}, y);
        assertArrayEquals(new double[]{.8, .2}, p[0]);
    }

    @Test void averagePrecisionUsesRecallStepsAtDistinctScoresIncludingTiedPositives() throws IOException {
        int[] y = {1, 0, 1, 0, 1, 0};
        double[][] p = {{.2, .8}, {.2, .8}, {.2, .8}, {.5, .5}, {.6, .4}, {.6, .4}};
        // At .8, two positives in three calls. At .4, three positives in six calls.
        assertEquals(11.0 / 18, evaluate(y, p, 1).metrics().get("average_precision"), EPS);
        var reordered = evaluate(new int[]{0, 0, 1, 1, 0, 1},
                new double[][]{p[5], p[1], p[0], p[2], p[3], p[4]}, 1);
        assertEquals(evaluate(y, p, 1), reordered);
    }

    @Test void uncalledPositiveReceivesZeroPrecisionAndSignedZeroScoresTie() throws IOException {
        Report report = evaluate(new int[]{1, 0, 0}, new double[][]{{1, 0}, {1, -0.0}, {1, 0}}, 1);
        checkLine(report.lines().get(1), "C2", 0, 0, 0, 1);
        assertEquals(0, report.metrics().get("precision"), EPS);
        assertEquals(.5, report.metrics().get("roc_auc"), EPS);
        assertEquals(1.0 / 3, report.metrics().get("average_precision"), EPS);
        assertEquals(.5, report.metrics().get("balanced_accuracy"), EPS);
    }

    @Test void multiclassF1AveragesIndividualScoresAndIncludesUncalledClasses() throws IOException {
        int[] y = {0, 0, 0, 1, 1, 2};
        double[][] p = {{.5, .5, 0}, {0, .5, .5}, {1, 0, 0}, {0, 1, 0}, {.5, 0, .5}, {.1, .6, .3}};
        Report report = evaluate(y, p, -1);
        assertEquals(Set.of("accuracy", "macro_f1", "weighted_f1"), report.metrics().keySet());
        assertEquals(.5, report.metrics().get("accuracy"), EPS);
        assertEquals(5, report.lines().size());
        checkLine(report.lines().get(0), "C1", 2.0 / 3, 2.0 / 3, 2.0 / 3, 3);
        checkLine(report.lines().get(1), "C2", 1.0 / 3, .5, .4, 2);
        checkLine(report.lines().get(2), "C3", 0, 0, 0, 1);
        checkLine(report.lines().get(3), "macro avg", 1.0 / 3, 7.0 / 18, 16.0 / 45, 6);
        checkLine(report.lines().get(4), "weighted avg", 4.0 / 9, .5, 7.0 / 15, 6);
        assertEquals(16.0 / 45, report.metrics().get("macro_f1"), EPS);
        assertEquals(7.0 / 15, report.metrics().get("weighted_f1"), EPS);
    }

    @Test void perfectAndReversedRankingsHaveDistinctPrecisionAndAuc() throws IOException {
        int[] y = {1, 0};
        var perfect = evaluate(y, new double[][]{{0, 1}, {1, 0}}, 1);
        for (double value : perfect.metrics().values()) assertEquals(1, value, EPS);
        var reversed = evaluate(y, new double[][]{{1, 0}, {0, 1}}, 1);
        assertEquals(0, reversed.metrics().get("roc_auc"), EPS);
        assertEquals(.5, reversed.metrics().get("average_precision"), EPS);
        assertEquals(0, reversed.metrics().get("f1"), EPS);
    }

    @Test void rejectsMissingClassesInconsistentShapesAndBadProbabilities() {
        int[] y = {0, 1};
        double[][] p = {{1, 0}, {0, 1}};
        assertThrows(IOException.class, () -> evaluate(null, p, 1));
        assertThrows(IOException.class, () -> evaluate(y, null, 1));
        assertThrows(IOException.class, () -> evaluate(new int[0], new double[0][], 1));
        for (int[] bad : new int[][]{{1, 1}, {0, 0}, {0, 2}, {-1, 1}, {0}})
            assertThrows(IOException.class, () -> evaluate(bad, p, 1));
        for (int bad : new int[]{-1, 0, 2})
            assertThrows(IOException.class, () -> evaluate(y, p, bad));
        assertThrows(IOException.class, () -> evaluate(y, new double[][]{{1, 0, 0}, {0, 1, 0}}, -1));
        assertThrows(IOException.class, () -> evaluate(new int[]{0, 1, 2},
                new double[][]{{1, 0, 0}, {0, 1, 0}, {0, 0, 1}}, 1));
        for (double[][] bad : new double[][][]{ {null, {0, 1}}, {{1, 0}, null}, {{1}, {1}},
                {{1, 0}, {1}}, {{1, 0}, {.1, .8}}, {{Double.NaN, 1}, {1, 0}},
                {{Double.POSITIVE_INFINITY, 0}, {0, 1}}, {{-.1, 1.1}, {0, 1}} })
            assertThrows(IOException.class, () -> evaluate(y, bad, 1));
    }

    @Test void upperBoundIncludesThirtyTwoClasses() throws IOException {
        int[] y = new int[33];
        double[][] p = new double[33][33];
        for (int i = 0; i < 33; i++) {
            y[i] = i;
            p[i][i] = 1;
        }
        assertThrows(IOException.class, () -> evaluate(y, p, -1));
        double[][] smaller = Arrays.stream(p, 0, 32).map(row -> Arrays.copyOf(row, 32)).toArray(double[][]::new);
        assertEquals(34, evaluate(Arrays.copyOf(y, 32), smaller, -1).lines().size());
    }

    @Test void aggregatesByNameWithEqualWeightAndStableOutputOrder() throws IOException {
        var first = new LinkedHashMap<String,Double>();
        first.put("b", 1.0);
        first.put("a", 0.0);
        var rows = List.of(first, Map.of("a", .6, "b", .4), Map.of("a", .6, "b", .1));
        assertEquals(List.of("b", "a"), List.copyOf(mean(rows).keySet()));
        assertEquals(.4, mean(rows).get("a"), EPS);
        assertEquals(.5, mean(rows).get("b"), EPS);
        assertEquals(Map.of("b", .4, "a", .6), median(rows));
        assertEquals(first, median(List.of(first)));
        assertEquals(.7, median(rows.subList(0, 2)).get("b"), EPS);
        var extreme = List.of(Map.of("a", Double.MAX_VALUE), Map.of("a", Double.MAX_VALUE));
        assertEquals(extreme.get(0), mean(extreme));
        assertEquals(extreme.get(0), median(extreme));
    }

    @Test void rejectsEmptyInconsistentOrNonfiniteAggregates() {
        Map<String,Double> one = Map.of("a", 1.0);
        List<List<Map<String,Double>>> invalid = Arrays.asList(null, List.of(), List.of(Map.of()),
                Arrays.asList(one, null), List.of(one, Map.of("b", 1.0)), List.of(one, Map.of("a", 1.0, "b", 0.0)),
                List.of(Map.of(" ", 0.0)), List.of(Collections.singletonMap("a", null)),
                List.of(one, Map.of("a", Double.NaN)), List.of(Map.of("a", Double.NEGATIVE_INFINITY)));
        for (var rows : invalid) {
            assertThrows(IOException.class, () -> mean(rows));
            assertThrows(IOException.class, () -> median(rows));
        }
    }
}
