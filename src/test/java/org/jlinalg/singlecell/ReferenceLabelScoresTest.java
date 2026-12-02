/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.io.BufferedReader;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class ReferenceLabelScoresTest {
    private static List<String[]> table(String name, int columns) throws Exception {
        var input = ReferenceLabelScoresTest.class.getResourceAsStream(
            "/org/jlinalg/singlecell/reference-label-scores/" + name);
        assertNotNull(input, "Complete original R operator fixture required");
        var result = new ArrayList<String[]>();
        try (var reader = new BufferedReader(new InputStreamReader(input, StandardCharsets.UTF_8))) {
            assertNotNull(reader.readLine());
            for (String line; (line = reader.readLine()) != null;) {
                String[] fields = line.split("\t", -1);
                assertEquals(columns, fields.length);
                result.add(fields);
            }
        }
        return result;
    }
    private static int[] integers(String text) {
        return text.equals("[]") ? new int[0]
            : Arrays.stream(text.split(",")).mapToInt(Integer::parseInt).toArray();
    }
    private static double[] numbers(String text) {
        if (text.equals("[]")) return new double[0];
        return Arrays.stream(text.split(",")).mapToDouble(value -> switch(value) {
            case "NA", "NaN" -> Double.NaN;
            case "Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> Double.parseDouble(value);
        }).toArray();
    }
    @Test void completeOriginalMatrixOperatorReference() throws Exception {
        var cases = table("weighted-cases.tsv", 8);
        assertEquals(132, cases.size(), "No successful prefix of source cases");
        long cells = 0;
        for (String[] row : cases) {
            double[][] actual = ReferenceLabelScores.scores(Integer.parseInt(row[1]),
                integers(row[2]), integers(row[3]), integers(row[4]), numbers(row[5]));
            double[] expected = numbers(row[6]);
            int[] labels = integers(row[7]);
            assertEquals(labels.length, actual.length, row[0]);
            int offset = 0;
            for (int query = 0; query < actual.length; query++) {
                assertEquals(labels[query], ReferenceLabelScores.firstMaximum(actual[query]), row[0]);
                for (double value : actual[query]) {
                    double wanted = expected[offset++];
                    if (Double.isInfinite(wanted)) assertEquals(wanted, value, row[0]);
                    else assertEquals(wanted, value, 2e-14 * Math.max(1, Math.abs(wanted)), row[0]);
                    cells++;
                }
            }
            assertEquals(expected.length, offset, row[0]);
        }
        assertEquals(4576L, cells, "Complete original score population required");
    }
    @Test void firstTiesMissingValuesSignedZeroAndInfinitiesFollowOriginalWhichMax() throws Exception {
        var cases = table("which-max.tsv", 3);
        assertEquals(12, cases.size());
        for (String[] row : cases) assertEquals(Integer.parseInt(row[2]),
            ReferenceLabelScores.firstMaximum(numbers(row[1])), row[0]);
    }
    @Test void malformedSparseInputsAreRefusedWithoutRepair() {
        assertThrows(IllegalArgumentException.class, () ->
            ReferenceLabelScores.scores(0, new int[]{0}, new int[]{0,0}, new int[0], new double[0]));
        assertThrows(IllegalArgumentException.class, () ->
            ReferenceLabelScores.scores(1, new int[]{1}, new int[]{0,0}, new int[0], new double[0]));
        assertThrows(IllegalArgumentException.class, () ->
            ReferenceLabelScores.scores(1, new int[]{-2}, new int[]{0,0}, new int[0], new double[0]));
        for (int[] pointers : new int[][]{{1,1},{0,2},{0,1,0,1}})
            assertThrows(IllegalArgumentException.class, () ->
                ReferenceLabelScores.scores(1, new int[]{0}, pointers, new int[]{0}, new double[]{1}));
        for (int[] indices : new int[][]{{-1},{1}})
            assertThrows(IllegalArgumentException.class, () ->
                ReferenceLabelScores.scores(1, new int[]{0}, new int[]{0,1}, indices, new double[]{1}));
        assertThrows(IllegalArgumentException.class, () ->
            ReferenceLabelScores.scores(1, new int[]{0}, new int[]{0,2}, new int[]{0,0}, new double[]{.5,.5}));
        for (double value : new double[]{-1,Double.NaN,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () ->
                ReferenceLabelScores.scores(1, new int[]{0}, new int[]{0,1}, new int[]{0}, new double[]{value}));
    }
}
