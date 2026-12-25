/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.List;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** Eligibility, visit-weighted type 7 quantiles and design checks without an R runtime. */
final class StudyTrajectoryTest {
    private static final String PAPER = cohort(10, true);
    @TempDir Path dir;
    private int attempt;

    private static String visit(int id, int age, int prs, String score, boolean ancestry) {
        var row = new StringBuilder("i").append(id).append('\t').append(age).append('\t').append(prs)
                .append('\t').append(score).append(id % 2 == 0 ? "\tF" : "\tM")
                .append('\t').append(12 + id % 5).append('\t').append(id % 2).append('\t').append(id % 3);
        for (int pc = 1; pc <= 10; pc++) row.append('\t').append((id * pc) % 13);
        if (ancestry) row.append(id % 3 == 0 ? "\tg2" : "\tg1");
        return row.append('\n').toString();
    }

    private static String cohort(int participants, boolean ancestry) {
        var data = new StringBuilder("id\tage\tprs\tscore\tsex\teducation\tapoe2dos\tapoe4dos");
        for (int pc = 1; pc <= 10; pc++) data.append("\tpc_").append(pc);
        if (ancestry) data.append("\tancestry");
        data.append('\n');
        for (int i = 1; i <= participants; i++) {
            for (int age : new int[]{60, 63, 66, 74, 80})
                data.append(visit(i, age, i, Integer.toString(2 * i - age), ancestry));
            if (participants == 10 && (i == 1 || i == 6))
                data.append(visit(i, i == 1 ? 80 : 65, i, "3.5", ancestry));
        }
        return data.toString();
    }

    private Path run(int expected, String data, String profile, String... extra) throws IOException {
        String key = "run" + ++attempt;
        Path input = dir.resolve(key + ".tsv"), out = dir.resolve(key);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("trajectory", "--input", input.toString(), "--out", out.toString(),
                "--profile", profile));
        Collections.addAll(args, extra);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = StudyRegressionCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, actual, log.toString(UTF_8));
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
            if (Files.isDirectory(out)) {
                try (var files = Files.list(out)) {
                    assertTrue(files.noneMatch(f -> f.getFileName().toString().endsWith(".tsv")));
                }
            }
        }
        assertFalse(Files.exists(out.resolve("work")));
        return out;
    }

    private Path prepare(String data, String profile) throws IOException {
        return run(0, data, profile, "--prepare-only", "true");
    }

    private static List<CSVRecord> read(Path out, String name) throws IOException {
        try (var reader = Files.newBufferedReader(out.resolve(name + ".tsv"));
             var parser = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            return parser.getRecords();
        }
    }

    private static CSVRecord design(Path out) throws IOException {
        var rows = read(out, "design");
        assertEquals(1, rows.size());
        return rows.get(0);
    }

    private static void check(CSVRecord r, String field, double expected) {
        assertEquals(expected, Double.parseDouble(r.get(field)), 1e-12, field);
    }

    @Test void unequalVisitCountsWeightQuantilesAndRetainAgeEndpoints() throws IOException {
        Path out = prepare(PAPER, "paper");
        var d = design(out);
        assertEquals("paper", d.get("profile"));
        check(d, "participants", 10);
        check(d, "visits", 52);
        check(d, "basis", 5);
        assertEquals("true", d.get("ancestry"));
        check(d, "median_age", 66);
        // Type 7 over visits has ranks 6.1, 26.5 and 46.9. One row per person would give 1.9, 5.5, 9.1.
        check(d, "p10", 1.1);
        check(d, "p50", 5.5);
        check(d, "p90", 9);
        var rows = read(out, "visits");
        assertEquals(52, rows.size());
        assertEquals(10, rows.stream().filter(r -> Double.parseDouble(r.get("age")) == 60).count());
        assertEquals(11, rows.stream().filter(r -> Double.parseDouble(r.get("age")) == 80).count());
        for (var r : rows) {
            int i = Integer.parseInt(r.get("id").substring(1));
            check(r, "prs", i);
            check(r, "age_centered", Double.parseDouble(r.get("age")) - 66);
            assertEquals(i == 1 ? "Q1" : i <= 5 ? "Q2" : i <= 9 ? "Q3" : "Q4", r.get("prs_qtile"));
        }
        assertTrue(read(out, "excluded").isEmpty());
    }

    @Test void tiesAtAllThreeQuantilesBelongToLowerGroup() throws IOException {
        Path out = prepare(cohort(11, true), "paper");
        var d = design(out);
        check(d, "p10", 2);
        check(d, "p50", 6);
        check(d, "p90", 10);
        var rows = read(out, "visits");
        assertEquals(55, rows.size());
        for (var r : rows) {
            int i = Integer.parseInt(r.get("id").substring(1));
            assertEquals(i <= 2 ? "Q1" : i <= 6 ? "Q2" : i <= 10 ? "Q3" : "Q4", r.get("prs_qtile"));
        }
    }

    @Test void filtersIncompleteAndOutOfRangeVisitsBeforeCountingParticipants() throws IOException {
        String extra = visit(11, 59, 11, "1", true) + visit(11, 60, 11, "2", true)
                + visit(12, 80, 12, "1", true) + visit(12, 81, 12, "2", true)
                + visit(13, 64, 13, "NA", true) + visit(13, 69, 13, "3", true);
        String data = PAPER.replace("i1\t60\t", extra + "i1\t60\t");
        Path out = prepare(data, "paper");
        var d = design(out);
        check(d, "visits", 52);
        check(d, "participants", 10);
        check(d, "p10", 1.1);
        check(d, "p90", 9);
        var excluded = read(out, "excluded");
        assertEquals(6, excluded.size());
        assertTrue(excluded.stream().noneMatch(r -> r.get("reason").isBlank()));
        assertEquals(List.of(1, 2, 3, 4, 5, 6),
                excluded.stream().map(r -> Integer.parseInt(r.get("row"))).sorted().toList());
        var first = read(out, "visits").stream().filter(r -> "7".equals(r.get("row"))).findFirst().orElseThrow();
        assertEquals("i1", first.get("id"));
        check(first, "score", -58);
    }

    @Test void archiveAllowsFourAgesPerGroupAndDoesNotRequireAncestry() throws IOException {
        String archive = cohort(10, false);
        String fewerAges = archive.replace("i10\t80\t", "i10\t74\t");
        var d = design(prepare(fewerAges, "archive"));
        assertEquals("archive", d.get("profile"));
        check(d, "basis", 4);
        assertEquals("false", d.get("ancestry"));
        run(2, archive, "paper", "--prepare-only", "true");
        run(2, PAPER.replace("i10\t80\t", "i10\t74\t"), "paper", "--prepare-only", "true");
        run(2, fewerAges.replace("i10\t74\t", "i10\t66\t"), "archive", "--prepare-only", "true");
    }

    @Test void rejectsTiedCutPointsAndChangingParticipantScores() throws IOException {
        String tied = PAPER.replaceAll("(?m)^(i[0-9]+\\t[0-9]+\\t)[0-9]+\\t", "$1-1\t");
        run(2, tied, "paper", "--prepare-only", "true");
        run(2, PAPER.replace("i3\t66\t3\t", "i3\t66\t9\t"), "paper", "--prepare-only", "true");
    }

    @Test void rejectsInvalidControlsAndIncompleteSchema() throws IOException {
        run(2, PAPER, "unknown", "--prepare-only", "true");
        run(2, PAPER, "paper", "--prepare-only", "sometimes");
        run(2, PAPER.replace("\tpc_10\t", "\tother\t"), "paper", "--prepare-only", "true");
        run(2, PAPER, "paper", "--prepare-only", "true", "--levels", "low,mid,high");
    }

    @Test void missingInputIsSkippedBeforePreparation() throws IOException {
        run(3, null, "paper", "--prepare-only", "true");
    }

    @Test void missingRuntimeIsSkippedWithoutPartialTables() throws IOException {
        run(3, PAPER, "paper", "--rscript", dir.resolve("absent-Rscript").toString());
    }
}
