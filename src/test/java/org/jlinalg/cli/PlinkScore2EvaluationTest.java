/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkScore2EvaluationTest {
    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private Map<String, String> evaluate(String[] phenotype, double[] scores) throws IOException {
        PlinkScore2Evaluation.write(dir, phenotype, scores, 1234, warnings);
        try (var table = PhmTables.open(dir.resolve("evaluation.tsv"))) {
            var rows = table.getRecords();
            assertEquals(1, rows.size());
            return rows.get(0).toMap();
        }
    }

    private static void check(Map<String, String> row, String key, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(key)), 1e-12, key);
    }

    @Test void reproducesRRejectionSampleAndTiedDeLongIntervalAfterMissingRows() throws IOException {
        // R 4.6.1 set.seed(1234), sd(replicate(1000, cor(x[sample.int(24, replace=TRUE)], y)^2)).
        // CI from pairwise case-control comparison matrix, including half-credit for tied scores.
        String[] phenotype = new String[27];
        for (int i = 0; i < 24; i++) phenotype[i] = i % 2 == 0 ? "1" : "2";
        phenotype[24] = "-9";
        phenotype[25] = "NA";
        phenotype[26] = "0";
        double[] scores = {1,4,3,9,2,7,5,4,6,6,8,1,7,3,2,1,5,6,2,8,3,4,4,6, -98, 100, 8};
        double[] original = scores.clone();
        var row = evaluate(phenotype, scores);
        assertArrayEquals(original, scores);
        assertEquals("24", row.get("n"));
        assertEquals("12", row.get("controls"));
        assertEquals("12", row.get("cases"));
        assertEquals("3", row.get("missing"));
        assertEquals("1000", row.get("resamples"));
        assertEquals("1234", row.get("seed"));
        assertEquals("<", row.get("direction"));
        check(row, "correlation", 0.19696315749903842);
        check(row, "correlation_sq", 0.038794485411991014);
        check(row, "corr_p", 0.35627348488863209);
        check(row, "corr_sq_sd", 0.057820430918829192);
        check(row, "AUC", 0.61111111111111116);
        check(row, "CI_LOW", 0.37436605682608171);
        check(row, "CI_HIGH", 0.84785616539614062);
    }

    @Test void reversedMedianDirectionPreservesSignedCorrelationAndUndefinedResampling() throws IOException {
        var row = evaluate(new String[]{"1","1","2","2"}, new double[]{8,8,3,3});
        assertEquals(">", row.get("direction"));
        check(row, "AUC", 1);
        check(row, "CI_LOW", 1);
        check(row, "CI_HIGH", 1);
        check(row, "correlation", -1);
        check(row, "corr_p", 0);
        assertEquals("NA", row.get("corr_sq_sd"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("reversed")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("undefined")));
    }

    @Test void equalMediansDoNotCauseAutomaticChoiceOfLargerArea() throws IOException {
        // Controls 0,2,10 and cases -10,2,3 have the same median. Wins = 0 + 1.5 + 2.
        var row = evaluate(new String[]{"1","1","1","2","2","2"}, new double[]{0,2,10,-10,2,3});
        assertEquals("<", row.get("direction"));
        check(row, "AUC", 3.5 / 9);
        check(row, "CI_LOW", 0);
    }

    @Test void evaluationRejectsMissingClassesConstantScoresAndMalformedRows() {
        String[] ok = {"1","1","2","2"};
        double[] scores = {1,2,3,4};
        assertThrows(IOException.class, () -> evaluate(ok, new double[]{2,2,2,2}));
        assertThrows(IOException.class, () -> evaluate(ok, new double[]{1,2,3,Double.NaN}));
        assertThrows(IOException.class, () -> evaluate(new String[]{"1","1","2","-9"}, scores));
        assertThrows(IOException.class, () -> evaluate(new String[]{"1","1","2","3"}, scores));
        assertThrows(IOException.class, () -> evaluate(new String[]{"1","1"}, scores));
        assertThrows(IOException.class, () -> PlinkScore2Evaluation.write(dir, ok, scores, Integer.MIN_VALUE, warnings));
        assertFalse(Files.exists(dir.resolve("evaluation.tsv")));
    }
}
