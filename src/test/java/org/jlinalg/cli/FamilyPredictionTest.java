/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class FamilyPredictionTest {
    @TempDir Path dir;
    private static final String HEADER =
            "id\tbeta_within\tse_within\tbeta_between\tse_between\tcovariance\tmean_size\tlambda";
    private static final String FIRST = "A\t1\t0.3\t-2\t0.4\t-0.1199\t2\t1";

    private Path run(int expected, String data) throws IOException {
        Path input = dir.resolve("effects.tsv"), out = dir.resolve("predicted");
        if (data != null) Files.writeString(input, data);
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            String[] args = {"fixed-contrast", "--format", "family", "--input", input.toString(),
                             "--out", out.toString()};
            assertEquals(expected, GctaWorkflowCli.run(args, stream, stream), bytes.toString());
        }
        if (expected != 0) {
            String label = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString().contains(label), bytes.toString());
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(label));
            assertFalse(Files.exists(out.resolve("results.tsv")));
        }
        return out;
    }

    private Map<String,Map<String,String>> results(Path out) throws IOException {
        var lines = Files.readAllLines(out.resolve("results.tsv"));
        String[] keys = lines.get(0).split("\t", -1);
        var table = new HashMap<String,Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            String[] fields = line.split("\t", -1);
            assertEquals(keys.length, fields.length);
            var row = new HashMap<String,String>();
            for (int j=0; j<keys.length; j++) assertNull(row.put(keys[j], fields[j]));
            assertNotNull(row.get("id"));
            assertNull(table.put(row.get("id"), row));
        }
        return table;
    }

    private static void check(Map<String,String> row, String key, double expected) {
        assertNotNull(row.get(key), key);
        assertEquals(expected, Double.parseDouble(row.get(key)), 1e-12, key);
    }

    @Test void nearCancellationAndOppositeCovarianceUseTheFullCrossTerm() throws IOException {
        var table = results(run(0, HEADER + "\n" + FIRST + "\nB\t1\t0.3\t-2\t0.4\t0.1199\t2\t1\n"));
        assertEquals(Set.of("A","B"), table.keySet());
        for (var row : table.values()) {
            check(row, "mean_size", 2);
            check(row, "lambda", 1);
            check(row, "c", 0.75);
            check(row, "estimate", -0.5);
        }
        // At c=.75 the two diagonal contributions are both .09.
        check(table.get("A"), "variance", 0.00015);
        check(table.get("A"), "se", Math.sqrt(0.00015));
        check(table.get("B"), "variance", 0.35985);
        check(table.get("B"), "se", Math.sqrt(0.35985));
    }

    @Test void fractionalMeanSizeAndIndependentObservedComparison() throws IOException {
        var out = run(0, HEADER + "\tobserved\tse_observed\n"
                + "A\t-1\t0.2\t1\t0.4\t0.02\t2.5\t0.5\t0.6\t0.1\n");
        var row = results(out).get("A");
        check(row, "c", 0.8);
        check(row, "estimate", -0.2);
        check(row, "variance", 0.1744);
        check(row, "observed", 0.6);
        check(row, "se_observed", 0.1);
        check(row, "difference", -0.8);
        check(row, "se_difference", Math.sqrt(0.1844));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT).contains("independen"));
    }

    @Test void shrinkageRemainsFiniteAtZeroAndVeryLargeRatios() throws IOException {
        var table = results(run(0, HEADER + "\nA\t1\t1\t4\t2\t0\t4\t0\nB\t1\t1\t4\t2\t0\t4\t1e308\n"));
        check(table.get("A"), "c", 1);
        check(table.get("A"), "estimate", 5);
        check(table.get("A"), "variance", 5);
        check(table.get("B"), "c", 0.25);
        check(table.get("B"), "estimate", 2);
        check(table.get("B"), "variance", 1.25);
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "B\tNaN\t1\t1\t1\t0\t2\t1",
            "B\t1\t1\tInfinity\t1\t0\t2\t1",
            "B\t1\t-1\t1\t1\t0\t2\t1",
            "B\t1\t1\t1\t-1\t0\t2\t1",
            "B\t1\t1\t1\t1\t0\t2\t-0.1",
            "B\t1\t1\t1\t1\t0\t0.99\t1",
            "B\t1\t1\t1\t1\t0\t2\tInfinity",
            "B\t1\t1\t1\t1\tNaN\t2\t1",
            "B\t1\t0.3\t1\t0.4\t0.12001\t2\t1",
            "B\t1\t0.3\t1\t0.4\t-0.12001\t2\t1",
            "B\t1\t1\t1\t1\t-1\t2\t0",
            "B\t1\t1\t1\t1\t\t2\t1",
            "B\t1\t1\t1\t1\t0\t2",
            "A\t2\t1\t1\t1\t0\t2\t1"
    })
    void badSecondRowNeverPublishesPartialEstimates(String bad) throws IOException {
        run(2, HEADER + "\n" + FIRST + "\n" + bad + "\n");
    }

    @ParameterizedTest
    @ValueSource(strings = {"observed", "se_observed"})
    void observedComparisonNeedsBothColumns(String column) throws IOException {
        run(2, HEADER + "\t" + column + "\n" + FIRST + "\t0.5\n");
    }

    @Test void missingInputPreservesSkipInstructions() throws IOException {
        run(3, null);
    }
}
