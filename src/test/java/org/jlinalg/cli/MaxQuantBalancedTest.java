/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class MaxQuantBalancedTest {
    @TempDir Path tmp;

    private static final int[][] VALUES = {
            {100, 5110, 1600, 4800, 1540, 5200, 1670, 13200, 14400, 13600},
            {100, 2400, 5400, 2100, 5850, 2600, 5100, 830, 870, 810},
            {100, 690, 510, 820, 470, 650, 930, 710, 680, 480},
            {100, 850, 830, 770, 660, 680, 795, 1060, 1040, 1160},
            {100, 440, 490, 730, 765, 690, 560, 390, 590, 720},
            {100, 115, 230, 186, 150, 85, 211, 127, 192, 158},
            {100, 235, 256, 370, 488, 480, 150, 90, 125, 165}
    };
    private static final String LAYOUT = "3\tA\n5\tA\n7\tA\n2\tB\n4\tB\n6\tB\n8\tC\n9\tC\n10\tC\n";

    private String export(boolean reconstructed) {
        var s = new StringBuilder("id\tProtein IDs\tReverse\tPotential contaminant\tOnly identified by site"
                + "\tUnique peptides\tRazor + unique peptides");
        if (reconstructed) s.append("\tSelected peptides");
        for (int c = 1; c <= 10; c++) s.append("\tReporter intensity corrected ").append(c);
        for (int id = 1; id <= VALUES.length; id++) {
            s.append('\n').append(id).append("\tP").append(id).append("\t\t\t\t1\t2");
            if (reconstructed) s.append("\t1");
            // A missing pool value removes only protein 7 from the reconstructed panel.
            for (int c = 0; c < 10; c++)
                s.append('\t').append(reconstructed && id == 7 && c == 0 ? 0 : VALUES[id - 1][c]);
        }
        return s.append('\n').toString();
    }

    @BeforeEach void setup() throws IOException {
        Files.writeString(tmp.resolve("groups.tsv"), export(false));
        Files.writeString(tmp.resolve("unique.tsv"), export(true));
        Files.writeString(tmp.resolve("profiles.tsv"), "profile\tpolicy\tfile\nunique_only\tunique\tunique.tsv\n");
        Files.writeString(tmp.resolve("channels.tsv"), "channel\tgroup\n" + LAYOUT);
        Files.writeString(tmp.resolve("design.tsv"), "sample\tgroup\n" + LAYOUT);
    }

    private Path run(String mode, int expected, String... extra) throws IOException {
        Path out = Files.createTempDirectory(tmp, "run").resolve("out");
        var args = new ArrayList<>(List.of(mode, "--groups", tmp.resolve("groups.tsv").toString(),
                "--permutations", "all", "--out", out.toString()));
        if (mode.equals("effects")) args.addAll(List.of("--profiles", tmp.resolve("profiles.tsv").toString(),
                "--design", tmp.resolve("channels.tsv").toString()));
        args.addAll(List.of(extra));
        var messages = new ByteArrayOutputStream();
        try (var log = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, MaxQuantTmtCli.run(args.toArray(String[]::new), log, log), messages::toString);
        }
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains(expected == 0 ? "Licensed search skipped" : "FAIL2"), warning);
        assertFalse(Files.exists(out.resolve("run")));
        if (expected != 0) try (var files = Files.list(out)) {
            assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")));
        }
        return out;
    }

    private static List<CSVRecord> rows(Path out, String file) throws IOException {
        try (var csv = AnalysisFileSupport.open(out.resolve(file))) {
            return csv.getRecords();
        }
    }

    private Map<String,CSVRecord> reference(String mode, int n) throws IOException {
        Path base = Files.createTempDirectory(tmp, "perseus"), out = base.resolve("out");
        var s = new StringBuilder("protein_id");
        for (int j = 1; j <= 10; j++) s.append('\t').append(j);
        for (int id = 1; id <= n; id++) {
            s.append('\n').append(id);
            for (int value : VALUES[id - 1]) s.append('\t').append(value);
        }
        Path matrix = Files.writeString(base.resolve("matrix.tsv"), s.append('\n').toString());
        var args = new ArrayList<>(List.of(mode, "--input", matrix.toString(),
                "--design", tmp.resolve("design.tsv").toString(), "--transform", "log2-median",
                "--permutations", "all", "--out", out.toString()));
        if (mode.equals("ttest")) args.addAll(List.of("--first", "A", "--second", "B"));
        var messages = new ByteArrayOutputStream();
        try (var log = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            assertEquals(0, PerseusCli.run(args.toArray(String[]::new), log, log), messages::toString);
        }
        var result = rows(out, "results.tsv");
        assertEquals(n, result.size());
        return result.stream().collect(Collectors.toMap(r -> r.get("protein_id"), r -> r));
    }

    private static double value(CSVRecord row, String key) {
        return Double.parseDouble(row.get(key));
    }

    @Test void precisionBoundsEncloseTheBalancedThresholdEstimates() throws IOException {
        var out = run("precision", 0);
        var reference = reference("ttest", 7);
        var table = rows(out, "precision.tsv");
        assertEquals(7, table.size());
        // Forty null tails over 72 shuffles at the third observed threshold.
        assertEquals(40.0 / (72 * 3), value(reference.get("6"), "q"), 1e-14);
        assertEquals("true", reference.get("1").get("pass"));
        assertEquals("false", reference.get("6").get("pass"));
        for (var row : table) {
            var t = reference.get(row.get("group_id"));
            assertEquals(value(t, "difference"), value(row, "effect"), 1e-13);
            assertEquals(value(t, "p"), value(row, "p"), 1e-13);
            double q = value(t, "q");
            assertEquals(q, value(row, "q"), 1e-14);
            assertTrue(value(row, "q_low") <= q && q <= value(row, "q_high"));
            assertEquals(t.get("pass"), row.get("selected"));
        }
    }

    @Test void effectsRecomputesBothTestsOnSharedCompleteRows() throws IOException {
        var out = run("effects", 0);
        var t = Map.of(7, reference("ttest", 7), 6, reference("ttest", 6));
        var f = Map.of(7, reference("anova", 7), 6, reference("anova", 6));
        assertEquals(468.0 / (1296 * 4), value(f.get(7).get("4"), "q"), 1e-14);
        var table = rows(out, "selections.tsv");
        assertEquals(25, table.size());
        for (String panel : List.of("own", "common")) {
            for (String profile : List.of("published", "unique_only")) {
                int n = panel.equals("own") && profile.equals("published") ? 7 : 6;
                var matches = table.stream().filter(row -> panel.equals(row.get("panel"))
                        && profile.equals(row.get("profile"))).toList();
                assertEquals(n, matches.size());
                assertEquals(t.get(n).keySet(), matches.stream().map(r -> r.get("id")).collect(Collectors.toSet()));
                for (var row : matches) {
                    String id = row.get("id");
                    assertEquals(value(t.get(n).get(id), "difference"), value(row, "difference"), 1e-13);
                    for (String test : List.of("t", "anova")) {
                        var ref = (test.equals("t") ? t : f).get(n).get(id);
                        assertEquals(value(ref, "p"), value(row, test + "_p"), 1e-13);
                        assertEquals(value(ref, "q"), value(row, test + "_q"), 1e-14);
                        assertEquals(ref.get("pass"), row.get(test + "_pass"));
                    }
                }
            }
        }
    }

    @Test void explicitSeedsAreInvalidForExhaustivePanels() throws IOException {
        for (String mode : List.of("precision", "effects")) run(mode, 2, "--t-seed", "7");
        run("effects", 2, "--anova-seed", "0");
    }
}
