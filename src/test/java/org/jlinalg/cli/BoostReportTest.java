/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BoostReportTest {
    @TempDir Path dir;
    private final Map<String,Object> meta = new HashMap<>();
    private final List<String> warnings = new ArrayList<>();

    // True-by-predicted counts [[2,2,0],[0,2,0],[1,0,0]]. The public format omits the counts.
    private static final String CSV = """
            ,precision,recall,f1-score
            "A, one",0.6666666666666666,0.5,0.5714285714285714
            NA,0.5,1,0.6666666666666666
            Other,0.0,0.0,0.0
            accuracy,0.5714285714285714,0.5714285714285714,0.5714285714285714
            macro avg,0.3888888888888889,0.5,0.4126984126984127
            weighted avg,0.5238095238095238,0.5714285714285714,0.5170068027210885
            """;

    private void run(String text) throws IOException {
        Path input = Files.writeString(dir.resolve("report.csv"), text);
        BoostReport.evaluate(input, dir, meta, warnings);
    }

    private void reject(String text) {
        assertThrows(IOException.class, () -> run(text));
        assertFalse(Files.exists(dir.resolve("summary.tsv")));
    }

    @Test void recomputesMacroScoresIncludingZeroAndMarksUnverifiedColumns() throws IOException {
        run(CSV.replace("\n", "\r\n"));
        var rows = Files.readAllLines(dir.resolve("summary.tsv"));
        assertEquals(2, rows.size());
        assertEquals("classes\tmacro_precision\tmacro_recall\tmacro_f1\treported_accuracy"
                + "\treported_weighted_precision\treported_weighted_recall\treported_weighted_f1", rows.get(0));
        var fields = rows.get(1).split("\t");
        assertEquals(8, fields.length);
        assertEquals("3", fields[0]);
        double[] expected = {7d/18, 0.5, 26d/63, 4d/7, 11d/21, 4d/7, 76d/147};
        for (int i = 0; i < expected.length; i++) assertEquals(expected[i], Double.parseDouble(fields[i+1]), 1e-14);
        assertEquals(3, meta.get("classes"));
        assertEquals(false, meta.get("support_available"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("support") && w.contains("predicted labels")));
    }

    @Test void rejectsInconsistentClassAndMacroScores() {
        reject(CSV.replace("NA,0.5,1,0.6666666666666666", "NA,0.5,1,0.6"));
        reject(CSV.replace("Other,0.0", "Other,0.1"));
        reject(CSV.replace("Other,0.0,0.0,0.0", "Other,0.0,0.0,1.0"));
        reject(CSV.replace("0.3888888888888889", "0.3888"));
        reject(CSV.replace(",0.5,0.4126984126984127", ",0.4,0.4126984126984127"));
        reject(CSV.replace("0.4126984126984127", "0.4375"));
    }

    @Test void checksAllAccuracyCopiesAndWeightedRecall() {
        reject(CSV.replace("accuracy,0.5714285714285714", "accuracy,0.5"));
        reject(CSV.replace(",0.5714285714285714,0.5714285714285714", ",0.5,0.5714285714285714"));
        reject(CSV.replace(",0.5714285714285714\nmacro", ",0.5\nmacro"));
        reject(CSV.replace(",0.5714285714285714,0.5170068027210885", ",0.5,0.5170068027210885"));
    }

    @Test void rejectsBadScoresEvenInReportedColumns() {
        for (String value : List.of("", "NA", "NaN", "Infinity", "0x1p0", "-.1", "1.01", "1e-500",
                "0.99999999999999999999999"))
            reject(CSV.replace("0.5170068027210885", value));
    }

    @Test void rejectsMissingDuplicateOrMisorderedRowsAndMalformedCsv() {
        for (String bad : List.of("", CSV.replace(",precision", "id,precision"), CSV.replace("Other", "NA"),
                CSV.replace("Other", " "), CSV.replace("Other", "\"Other"), CSV.replace("Other", "\"a\nb\""),
                CSV.replace("Other,0.0", "Other"), CSV.replace("Other", "Other,1"), CSV + "\n",
                CSV.replace("Other", "macro avg"), CSV.replace("accuracy", "macro avg"),
                CSV.substring(0, CSV.indexOf("weighted avg")), CSV + "extra,0,0,0\n"))
            reject(bad);
    }

    @Test void preservesPreviousOutput() throws IOException {
        Path previous = Files.writeString(dir.resolve("summary.tsv"), "prior");
        assertThrows(IOException.class, () -> run(CSV));
        assertEquals("prior", Files.readString(previous));
    }
}
