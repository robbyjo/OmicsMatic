/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class QvalueGroupedTest {
    @TempDir Path temp;
    private static final String HEADER = "tissue\tsex\tid\tp\n";

    private Path run(int expected, String data, String groups, boolean gzip, String... extra) throws IOException {
        Path root = Files.createTempDirectory(temp, "case-");
        Path file = root.resolve(gzip ? "input.tsv.gz" : "input.tsv"), out = root.resolve("results");
        if (data != null) {
            if (gzip) {
                try (var stream = new GZIPOutputStream(Files.newOutputStream(file))) {
                    stream.write(data.getBytes(UTF_8));
                }
            } else Files.writeString(file, data);
        }
        var args = new ArrayList<>(List.of("grouped", "--input", file.toString(), "--group-columns", groups,
                "--p-column", "p", "--id-column", "id", "--out", out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, QvalueCli.run(args.toArray(String[]::new), console, console), log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
            for (String name : List.of("families.tsv", "rows.tsv", "lambda.tsv"))
                assertFalse(Files.exists(out.resolve(name)), name);
        }
        return out;
    }

    private static List<CSVRecord> read(Path dir, String name) throws IOException {
        try (var table = PhmTables.open(dir.resolve(name))) {
            return table.getRecords();
        }
    }

    private static List<String> column(List<CSVRecord> records, String field) {
        return records.stream().map(r -> r.get(field)).toList();
    }

    private static void number(CSVRecord row, String field, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(field)), 1e-12, field);
    }

    @Test void interleavedGzipFamiliesPreserveOrderAndNeverJoinKeysByDelimiter() throws IOException {
        // Both pairs would flatten to x|y|z. The first has tied P=.04 at ranks 1 and 2.
        String data = HEADER + "x|y\tz\t\"a \"\"sample\"\"\"\t.04\nx\ty|z\tsame\t.04\n"
                + "x|y\tz\tmissing\tNA\nx\ty|z\tend\t.8\nx|y\tz\tsame\t.04\nx|y\tz\tlast\t.5\n";
        Path out = run(0, data, "tissue,sex", true, "--pi0", ".5", "--lfdr-out", "false", "--fdr-level", ".035");
        var rows = read(out, "rows.tsv");
        assertEquals(List.of("1", "2", "3", "4", "5", "6"), column(rows, "row"));
        assertEquals(List.of("a \"sample\"", "same", "missing", "end", "same", "last"), column(rows, "id"));
        assertEquals(List.of("1", "2", "1", "2", "1", "1"), column(rows, "family"));
        assertEquals(List.of("TRUE", "FALSE", "NA", "FALSE", "TRUE", "FALSE"), column(rows, "significant"));
        number(rows.get(0), "qvalue", .03);
        number(rows.get(1), "qvalue", .04);
        for (String key : List.of("p", "qvalue", "lfdr")) assertEquals("NA", rows.get(2).get(key));
        number(rows.get(3), "qvalue", .4);
        number(rows.get(4), "qvalue", .03);
        number(rows.get(5), "qvalue", .25);
        var families = read(out, "families.tsv");
        assertEquals(List.of("1", "2"), column(families, "family"));
        assertEquals(List.of("x|y", "x"), column(families, "tissue"));
        assertEquals(List.of("z", "y|z"), column(families, "sex"));
        assertEquals(List.of("4", "2"), column(families, "rows"));
        assertEquals(List.of("3", "2"), column(families, "n"));
        for (var family : families) {
            number(family, "pi0", .5);
            number(family, "pi1", .5);
        }
        assertTrue(read(out, "lambda.tsv").isEmpty());
    }

    @Test void singleLambdaCountsEqualityAndKeepsTheRawEstimateBeforeCapping() throws IOException {
        String data = HEADER + "A\tF\ta\t.5\nB\tF\tb\t.1\nA\tM\tc\t.1\nB\tM\td\t.6\n"
                + "A\tF\te\t.01\nB\tF\tf\t.9\nA\tF\tg\t.02\n";
        Path out = run(0, data, "tissue", false, "--mode", "pi0", "--lambda", ".5");
        var families = read(out, "families.tsv");
        assertEquals(2, families.size());
        number(families.get(0), "pi0", .5);
        number(families.get(1), "pi0", 1);
        number(families.get(1), "pi1", 0);
        var grid = read(out, "lambda.tsv");
        assertEquals(List.of("1", "2"), column(grid, "family"));
        number(grid.get(0), "pi0_lambda", .5);
        number(grid.get(1), "pi0_lambda", 4.0 / 3);
        for (var row : grid) {
            number(row, "lambda", .5);
            assertEquals("NA", row.get("pi0_smooth"));
        }
        for (var row : read(out, "rows.tsv")) assertEquals("NA", row.get("qvalue"));
    }

    @Test void localDensityMatchesSeparateFitsForEachSexWithinTissue() throws IOException {
        double[] female = {.001, .04, .1, .2, .3, .35, .42, .47, .54, .63, .78, .94, .995};
        double[] male = {.001, .002, .003, .004, .04, .05, .06, .07, .08, .1, .4, .5, .998};
        var data = new StringBuilder(HEADER);
        for (int i = 0; i < female.length; i++) {
            data.append("blood\tF\tv").append(i).append('\t').append(female[i]).append('\n');
            data.append("blood\tM\tv").append(i).append('\t').append(male[i]).append('\n');
        }
        Path out = run(0, data.toString(), "tissue,sex", false, "--mode", "lfdr", "--pi0-method", "bootstrap");
        var rows = read(out, "rows.tsv");
        assertEquals(female.length + male.length, rows.size());
        var options = Map.of("pi0-method", "bootstrap");
        var f = QvalueNative.analyze(female, options, false, true);
        var m = QvalueNative.analyze(male, options, false, true);
        for (int i = 0; i < female.length; i++) {
            number(rows.get(2 * i), "lfdr", f.lfdr()[i]);
            number(rows.get(2 * i + 1), "lfdr", m.lfdr()[i]);
        }
        for (var row : rows) assertEquals("NA", row.get("qvalue"));
    }

    @Test void truncationUsesEachFamilyMaximumAndReportsOriginalProbabilities() throws IOException {
        String data = HEADER + "A\tF\ta\t.05\nB\tF\tb\t.05\nA\tF\tc\t.2\nB\tF\td\t.5\n";
        Path out = run(0, data, "tissue", false, "--mode", "truncp", "--pi0", "1", "--lfdr-out", "false");
        var rows = read(out, "rows.tsv");
        number(rows.get(0), "p", .05);
        number(rows.get(0), "qvalue", .5);
        number(rows.get(1), "qvalue", .2);
        number(rows.get(2), "qvalue", 1);
        number(rows.get(3), "qvalue", 1);
    }

    @Test void pfdrDistinguishesAnObservedZeroFromMissingAndIsolatesOtherFamilies() throws IOException {
        String data = HEADER + "A\tF\ta\t0\nB\tF\tb\t.5\nA\tF\tc\tNA\nA\tF\td\t.5\n";
        Path out = run(0, data, "tissue", false, "--mode", "estimate", "--pi0", "1", "--lfdr-out", "false",
                "--pfdr", "true", "--fdr-level", ".7");
        var rows = read(out, "rows.tsv");
        assertEquals("NaN", rows.get(0).get("qvalue"));
        number(rows.get(1), "qvalue", 1);
        assertEquals("NA", rows.get(2).get("qvalue"));
        number(rows.get(3), "qvalue", 2.0 / 3);
        assertEquals(List.of("NA", "FALSE", "NA", "TRUE"), column(rows, "significant"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("pFDR"));
    }

    @Test void rejectsInvalidKeysOptionsAndLateErrorsWithoutPartialTables() throws IOException {
        String data = HEADER + "A\tF\ta\t.1\nA\tF\tb\t.8\n";
        for (String groups : List.of("tissue,tissue", "tissue,unknown", "tissue,"))
            run(2, data, groups, false, "--pi0", ".5", "--lfdr-out", "false");
        for (String row : List.of("\tF\tc\t.8", "B\t\tc\t.8", "B\tF\tc\t1.01", "B\tF\tc\t-1", "B\tF\tc\tInf"))
            run(2, data + row + "\n", "tissue,sex", false, "--pi0", ".5", "--lfdr-out", "false");
        run(2, data, "tissue", false, "--mode", "unknown", "--pi0", ".5");
        run(2, data, "tissue", false, "--pi0", ".5", "--fdr-level", "0");
        run(2, data, "tissue", false, "--pi0", "1.5");
        // The first family's null fraction is estimable. The second has no P at or above lambda.
        run(2, data + "B\tF\tc\t.1\n", "tissue", false, "--lambda", ".5", "--lfdr-out", "false");
    }

    @Test void missingInputIsAnExplicitSkip() throws IOException {
        Path out = run(3, null, "tissue,sex", false);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
    }
}
