/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class BorutaHistoryTest {
    @TempDir Path tmp;
    private static final String HEADER = "run\tX1\tX2\tshadowMax\tshadowMean\tshadowMin\n";
    private static final String DECISIONS = "feature\toriginal\tfinal\n";
    private static final String GOOD = "X1\tConfirmed\tConfirmed\nX2\tRejected\tRejected\n";
    private static final String FIRST = "1\t2\t1\t1\t0\t-1\n";
    private final List<String> warnings = new ArrayList<>();

    private Path check(String decisions, String history, int maxRuns, boolean rough) throws IOException {
        Files.writeString(tmp.resolve("decisions.tsv"), DECISIONS + decisions);
        Files.writeString(tmp.resolve("history.tsv"), HEADER + history);
        Path out = Files.createTempDirectory(tmp, "accepted");
        BorutaHistory.accept(tmp, out, List.of("feature \"alpha\"", "beta"), maxRuns, rough, warnings);
        return out;
    }

    @Test void computesFiniteMediansAndRetainsAliasedHistoryExactly() throws Exception {
        String history = FIRST + "2\t5\t-3\t1\t0\t-1\n3\t-1e1\t-Inf\t0\t0\t0\n";
        Path out = check(GOOD, history, 100, true);
        assertEquals(HEADER + history, Files.readString(out.resolve("history.tsv")));
        try (var reader = Files.newBufferedReader(out.resolve("features.tsv"));
             var table = CSVFormat.TDF.parse(reader)) {
            var rows = table.getRecords();
            assertEquals(3, rows.size());
            assertEquals(List.of("feature", "original", "final", "finite_runs", "median", "selected"),
                    rows.get(0).toList());
            assertEquals(List.of("feature \"alpha\"", "Confirmed", "Confirmed", "3", "2.0", "true"),
                    rows.get(1).toList());
            assertEquals(List.of("beta", "Rejected", "Rejected", "2", "-1.0", "false"), rows.get(2).toList());
        }
        assertTrue(warnings.isEmpty());
    }

    @Test void acceptsRoughFixInEitherDirection() throws Exception {
        String decisions = "X1\tTentative\tConfirmed\nX2\tTentative\tRejected\n";
        Path out = check(decisions, FIRST, 1, true);
        var result = Files.readString(out.resolve("features.tsv"));
        assertTrue(result.contains("\tTentative\tConfirmed\t1\t2.0\ttrue\n"));
        assertTrue(result.contains("beta\tTentative\tRejected\t1\t1.0\tfalse\n"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("TentativeRoughFix")));
    }

    @Test void unresolvedFeaturesStayUnselectedAndAreReported() throws Exception {
        var out = check("X1\tRejected\tRejected\nX2\tTentative\tTentative\n", FIRST, 2, false);
        assertTrue(Files.readString(out.resolve("features.tsv")).contains("beta\tTentative\tTentative\t1\t1.0\tfalse\n"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("unresolved")));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("No confirmed")));
    }

    @Test void evenMedianAvoidsOverflowAndUnderflow() throws Exception {
        String row = "\t1e308\t4.9e-324\t1\t0\t-1\n";
        Path out = check(GOOD, "1" + row + "2" + row, 2, false);
        var result = Files.readString(out.resolve("features.tsv"));
        assertTrue(result.contains("\t2\t1.0E308\ttrue\n"));
        assertTrue(result.contains("\t2\t4.9E-324\tfalse\n"));
    }

    @Test void rejectsUnexpectedOrMissingDecisions() {
        for (String bad : List.of("", GOOD + "\n", GOOD.replace("X1", "X2"), GOOD.replace("X2", "X3"),
                GOOD.replace("Confirmed", "accepted"), GOOD.replace("X2\t", "X2\t\t"),
                GOOD.replaceFirst("Confirmed", "Rejected"), GOOD.replace("Rejected", "Tentative")))
            assertThrows(IOException.class, () -> check(bad, FIRST, 2, true));
        assertThrows(IOException.class, () -> check(GOOD.replaceFirst("Confirmed", "Tentative"), FIRST, 2, false));
    }

    @Test void inactiveFeaturesMustHaveBeenRejectedAndCannotReturn() {
        String inactive = "2\t1\t-Inf\t5\t4\t3\n";
        assertThrows(IOException.class, () -> check(GOOD, FIRST.replace("\t2\t1", "\t2\t-Inf"), 3, true));
        assertThrows(IOException.class, () -> check(GOOD, FIRST + inactive.replace("\t1\t", "\t-Inf\t"), 3, true));
        assertThrows(IOException.class, () -> check(GOOD.replaceFirst("Rejected", "Tentative"),
                FIRST + inactive, 3, true));
        assertThrows(IOException.class, () -> check(GOOD, FIRST + inactive + "3\t1\t7\t2\t1\t0\n", 3, true));
        assertThrows(IOException.class, () -> check(GOOD.replace("Confirmed", "Rejected"),
                FIRST + "2\t-Inf\t-Inf\t0\t0\t0\n", 3, false));
    }

    @Test void rejectsInvalidDecimalAndShadowValues() {
        for (String bad : List.of("", "NaN", "Inf", "Infinity", "-Infinity", "1e500", "1e-500", " 1", "0x1p1"))
            assertThrows(IOException.class, () -> check(GOOD, "1\t" + bad + "\t2\t3\t0\t-1\n", 10, false));
        for (String shadow : List.of("1\t2\t-1", "2\t1\t2", "3\t2\t-Inf", "NaN\t0\t0", "0\tNA\t0"))
            assertThrows(IOException.class, () -> check(GOOD, "1\t2\t1\t" + shadow + "\n", 10, false));
    }

    @Test void requiresContiguousBoundedHistoryWithExactColumns() {
        for (String bad : List.of("", "\n", FIRST + FIRST, FIRST + "3\t1\t1\t1\t0\t-1\n",
                "1\t1\t1\t0\t-1\n", FIRST.stripTrailing() + "\t0\n", FIRST + "\n"))
            assertThrows(IOException.class, () -> check(GOOD, bad, 3, true));
        assertThrows(IOException.class, () -> check(GOOD, FIRST + "2\t1\t2\t1\t0\t-1\n", 1, true));
    }

    @Test void validatesHeaderAndAliasOrderBeforePublishing() throws Exception {
        var out = Files.createDirectory(tmp.resolve("out"));
        Files.writeString(tmp.resolve("history.tsv"), HEADER.replace("X1\tX2", "X2\tX1") + FIRST);
        Files.writeString(tmp.resolve("decisions.tsv"), DECISIONS + GOOD);
        assertThrows(IOException.class, () -> BorutaHistory.accept(tmp, out, List.of("a", "b"), 10, true, warnings));
        Files.writeString(tmp.resolve("history.tsv"), HEADER + FIRST);
        Files.writeString(tmp.resolve("decisions.tsv"), DECISIONS.replace("original", "initial") + GOOD);
        assertThrows(IOException.class, () -> BorutaHistory.accept(tmp, out, List.of("a", "b"), 10, true, warnings));
        assertFalse(Files.exists(out.resolve("features.tsv")));
        assertFalse(Files.exists(out.resolve("history.tsv")));
    }
}
