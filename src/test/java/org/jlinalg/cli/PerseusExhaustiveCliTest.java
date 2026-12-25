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
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class PerseusExhaustiveCliTest {
    @TempDir Path tmp;
    private static final String DESIGN = "sample\tgroup\na\tA\nb\tA\nc\tB\nd\tB\n";
    private static final String HEADER = "protein_id\ta\tb\tc\td\n";
    private static final String DATA = HEADER + "r1\t1\t2\t4\t8\nr2\t2\t4\t8\t16\nr3\t4\t8\t16\t32\n";
    private static final String THREE = "sample\tgroup\na\tA\nd\tB\ng\tC\nb\tA\ne\tB\nh\tC\nc\tA\nf\tB\ni\tC\n";
    private static final String NINE = "protein_id\ta\tb\tc\td\te\tf\tg\th\ti\nx\t1\t2\t3\t4\t5\t6\t7\t8\t9\n";
    private static final String[] ALL = {"--permutations", "all"};

    private Path run(int code, String mode, String matrix, String design, String... options) throws IOException {
        Path dir = Files.createTempDirectory(tmp, "check"), out = dir.resolve("result");
        Path input = dir.resolve("measurements.tsv"), layout = dir.resolve("design.tsv");
        if (matrix != null) Files.writeString(input, matrix);
        Files.writeString(layout, design);
        var args = new ArrayList<>(List.of(mode, "--input", input.toString(),
                "--design", layout.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var messages = new ByteArrayOutputStream();
        try (var log = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            assertEquals(code, PerseusCli.run(args.toArray(String[]::new), log, log), messages::toString);
        }
        if (code != 0) {
            String marker = code == 2 ? "FAIL2" : "SKIP3";
            assertTrue(messages.toString().contains(marker), messages::toString);
            if (code == 2 && !Files.exists(out)) return out;
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            assertFalse(Files.exists(out.resolve("work")));
            try (var files = Files.list(out)) {
                assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        return out;
    }

    private static List<String> thresholds(Path out, int paths) throws IOException {
        var manifest = Files.readAllLines(out.resolve("manifest.yaml"));
        assertTrue(manifest.contains("randomization: balanced_exhaustive"), manifest::toString);
        assertTrue(manifest.contains("permutations: " + paths), manifest::toString);
        var table = Files.readAllLines(out.resolve("thresholds.tsv"));
        assertEquals("p_s0\tobserved_at_or_below\tnull_at_or_below\tpermutations\tq\tpass", table.get(0));
        return table.subList(1, table.size());
    }

    private static double threshold(String line, int observed, long nulls, int paths, double q, boolean pass) {
        String[] cells = line.split("\t", -1);
        assertEquals(6, cells.length);
        assertEquals(observed, Integer.parseInt(cells[1]));
        assertEquals(nulls, Long.parseLong(cells[2]));
        assertEquals(paths, Integer.parseInt(cells[3]));
        assertEquals(q, Double.parseDouble(cells[4]), 1e-14);
        assertEquals(Boolean.toString(pass), cells[5]);
        return Double.parseDouble(cells[0]);
    }

    @Test void unequalInterleavedGroupsWeightEveryOrderedShuffle() throws IOException {
        String layout = "sample\tgroup\na\tA\nc\tB\nb\tA\nd\tB\ne\tB\n";
        String matrix = "protein_id\ta\tb\tc\td\te\nx\t0\t2\t1\t5\t8\n";
        var out = run(0, "ttest", matrix, layout, ALL);
        var table = thresholds(out, 24);
        assertEquals(1, table.size());
        // AB sources put one A and one B in the smaller destination (two paths per pair).
        // BA sources put two Bs there (four paths per pair). Only {0,1} and {5,8}
        // meet the observed absolute difference, giving (2 + 4)/24, not 2/9.
        double p = threshold(table.get(0), 1, 6, 24, 0.25, false);
        String[] row = Files.readAllLines(out.resolve("results.tsv")).get(1).split("\t");
        assertEquals(-11.0 / 3, Double.parseDouble(row[1]), 1e-12);
        assertEquals(p, Double.parseDouble(row[7]));
        assertEquals(0.25, Double.parseDouble(row[8]));
    }

    @Test void inclusiveTiesAndLastQualifyingThresholdDeterminePass() throws IOException {
        StringBuilder m = new StringBuilder(HEADER).append("strong\t0\t1\t8\t9\n");
        for (int i = 0; i < 9; i++)
            m.append("middle").append(i).append(i % 2 == 0 ? "\t0\t1\t4\t5\n" : "\t4\t5\t0\t1\n");
        m.append("crossed\t0\t8\t1\t9\nflat\t2\t2\t2\t2\n");
        var out = run(0, "ttest", m.toString(), DESIGN, ALL);
        var table = thresholds(out, 8);
        assertEquals(4, table.size());
        // Four shuffles of crossed reproduce the strong tail exactly. All nine middle
        // rows enter together, making the second threshold the last one at or below 5%.
        double a = threshold(table.get(0), 1, 4, 8, 0.5, true);
        double b = threshold(table.get(1), 10, 4, 8, 0.05, true);
        double c = threshold(table.get(2), 11, 44, 8, 0.5, false);
        assertTrue(a < b && b < c && c < 1);
        assertEquals(1.0, threshold(table.get(3), 12, 96, 8, 1, false));
        var result = Files.readAllLines(out.resolve("results.tsv"));
        assertEquals(13, result.size());
        for (int i = 1; i <= 12; i++) {
            String[] row = result.get(i).split("\t");
            assertEquals(i == 1 ? a : i <= 10 ? b : i == 11 ? c : 1, Double.parseDouble(row[7]));
            assertEquals(i == 12 ? 1 : i == 1 || i == 11 ? 0.5 : 0.05, Double.parseDouble(row[8]), 1e-14);
            assertEquals(Boolean.toString(i <= 10), row[9]);
        }
    }

    @Test void anovaUsesAllThreeGroupsAndTheS0Tail() throws IOException {
        var out = run(0, "anova", NINE, THREE, "--permutations", "all", "--s0", "0.1");
        var table = thresholds(out, 1296);
        assertEquals(1, table.size());
        double p = threshold(table.get(0), 1, 0, 1296, 0, true);
        assertEquals(0.00144242792843625, p, 1e-12);
        var repeated = run(0, "anova", NINE, THREE, "--s0", "0.1", "--permutations", "all");
        for (String file : List.of("thresholds.tsv", "results.tsv"))
            assertEquals(-1L, Files.mismatch(out.resolve(file), repeated.resolve(file)));
    }

    @Test void twoGroupSelectionCountsOnlyTheSelectedColumns() throws IOException {
        var out = run(0, "ttest", NINE, THREE, "--first", "C", "--second", "A", "--permutations", "all");
        var table = thresholds(out, 72);
        assertEquals(1, table.size());
        threshold(table.get(0), 1, 0, 72, 0, true);
        String[] row = Files.readAllLines(out.resolve("results.tsv")).get(1).split("\t");
        assertEquals(6, Double.parseDouble(row[1]));
    }

    @Test void noTestableRowsLeaveBothTablesHeaderOnly() throws IOException {
        var out = run(0, "ttest", HEADER + "partial\t0\tNA\t1\t2\n", DESIGN, ALL);
        assertTrue(thresholds(out, 8).isEmpty());
        assertEquals(1, Files.readAllLines(out.resolve("results.tsv")).size());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO TESTABLE ROWS"));
    }

    @Test void diaUsesItsSeedForImputationBeforeExhaustiveTesting() throws IOException {
        String raw = DATA + "r4\t8\t16\t0\tNA\nr5\t8\t0\t0\t16\n";
        var all = run(0, "dia", raw, DESIGN, "--seed", "7", "--permutations", "all");
        var sampled = run(0, "dia", raw, DESIGN, "--seed", "7", "--permutations", "8");
        assertFalse(thresholds(all, 8).isEmpty());
        assertEquals(3, Files.readAllLines(all.resolve("imputed.tsv")).size());
        for (String file : List.of("imputed.tsv", "parameters.tsv", "matrix.tsv", "excluded.tsv"))
            assertEquals(-1L, Files.mismatch(all.resolve(file), sampled.resolve(file)));
        var recheck = run(0, "ttest", Files.readString(all.resolve("matrix.tsv")), DESIGN,
                "--s0", "0.1", "--permutations", "all");
        for (String file : List.of("results.tsv", "thresholds.tsv"))
            assertEquals(-1L, Files.mismatch(all.resolve(file), recheck.resolve(file)));
    }

    @Test void acceptsOnlySeedsThatAreUsed() throws IOException {
        for (String mode : List.of("ttest", "anova")) {
            run(2, mode, DATA, DESIGN, "--seed", "1", "--permutations", "all");
            run(2, mode, DATA, DESIGN, "--permutations", "8");
            run(2, mode, DATA, DESIGN);
        }
        run(2, "dia", DATA, DESIGN, ALL);
        run(2, "dia", DATA, DESIGN, "--seed", "7.1", "--permutations", "all");
        run(2, "ibaq", DATA, DESIGN, "--reference", "A", "--permutations", "all");
    }

    @Test void unavailableMatrixSkipsAndPublishesNoThresholds() throws IOException {
        run(3, "anova", null, THREE, ALL);
    }

    private void rejectLarge(int n, int count) throws IOException {
        var design = new StringBuilder("sample\tgroup\n");
        var matrix = new StringBuilder("protein_id");
        var values = new StringBuilder();
        for (int i = 0; i < n; i++) {
            design.append("s").append(i).append(i < 5 ? "\tA\n" : "\tB\n");
            matrix.append("\ts").append(i);
            values.append('\t').append(i);
        }
        matrix.append('\n');
        for (int i = 0; i < count; i++) matrix.append("p").append(i).append(values).append('\n');
        Path out = run(2, "ttest", matrix.toString(), design.toString(), ALL);
        String message = Files.readString(out.resolve("WARNINGS.md")).toLowerCase(java.util.Locale.ROOT);
        assertTrue(message.contains("permut"), message);
    }

    @Test void guardsPathCountEvenForASingleProtein() throws IOException {
        rejectLarge(11, 1); // 2! 5! 6! = 172,800 paths
        rejectLarge(30, 1); // 25! alone would overflow a long
    }

    @Test void guardsTotalPermutedRowsEvenWithinPathCountLimit() throws IOException {
        rejectLarge(10, 3473); // 28,800 paths times 3,473 rows = 100,022,400
    }
}
