/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class PerseusDiaRanksCliTest {
    @TempDir Path tmp;
    private static final String DESIGN = "sample\tgroup\na\tA\nb\tA\nc\tB\nd\tB\n";
    private static final String HEADER = "protein_id\ta\tb\tc\td\n";
    private static final String TIES = HEADER + "neg\t1\t2\t4\t8\nz\t4\t8\t1\t2\n"
            + "same\t1\t2\t1\t2\na\t4\t8\t1\t2\n";
    private static final String RAW = HEADER + "one\t1\t2\t4\t8\ntwo\t2\t4\t8\t16\n"
            + "drop\t8\t0\t0\t16\nthree\t4\t8\t16\t32\nright\t8\t16\t0\tNA\nleft\t\t2\t16\t32\n";
    private static final List<String> IDS = List.of("one", "two", "three", "right", "left");

    private Path run(int code, String mode, String data, String... flags) throws IOException {
        Path dir = Files.createTempDirectory(tmp, "case"), dest = dir.resolve("result");
        Path input = dir.resolve("input.tsv");
        if (data != null) Files.writeString(input, data);
        Path design = Files.writeString(dir.resolve("design.tsv"), DESIGN);
        var args = new ArrayList<>(List.of(mode, "--input", input.toString(),
                "--design", design.toString(), "--out", dest.toString()));
        Collections.addAll(args, flags);
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            int actual = PerseusCli.run(args.toArray(String[]::new), console, console);
            assertEquals(code, actual, log.toString(UTF_8));
        }
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(marker), log.toString(UTF_8));
            if (code == 2 && !Files.exists(dest)) return dest;
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            try (var files = Files.list(dest)) {
                assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        return dest;
    }

    private static List<Map<String,String>> table(Path out, String name) throws IOException {
        try (var reader = AnalysisFileSupport.open(out.resolve(name + ".tsv"))) {
            return reader.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    private static double value(Map<String,String> row, String field) {
        return Double.parseDouble(row.get(field));
    }

    private static List<String> column(List<Map<String,String>> rows, String field) {
        return rows.stream().map(r -> r.get(field)).toList();
    }

    @Test void rankUsesSignedProductAndStableCompetitionTies() throws IOException {
        Path plain = run(0, "dia", TIES, "--seed", "7", "--permutations", "10");
        Path ranked = run(0, "dia", TIES, "--seed", "7", "--permutations", "10", "--rank-by", "p");
        assertFalse(Files.exists(plain.resolve("ranked.tsv")));
        assertFalse(Files.exists(ranked.resolve("seed-tests.tsv")));
        assertEquals(-1L, Files.mismatch(plain.resolve("results.tsv"), ranked.resolve("results.tsv")));
        assertEquals("rank\tprotein_id\tdifference\tp\tp_s0\tscore\tpass",
                Files.readAllLines(ranked.resolve("ranked.tsv")).get(0));
        var rows = table(ranked, "ranked");
        assertEquals(List.of("z", "a", "same", "neg"), column(rows, "protein_id"));
        assertEquals(List.of("1", "1", "3", "4"), column(rows, "rank"));
        // Difference 2, standard error sqrt(1/2), df 2. Use the closed-form two-sided tail.
        double score = 2 * (1 - Math.sqrt(8.0 / 10));
        assertEquals(score, value(rows.get(0), "score"), 1e-12);
        assertEquals(0, value(rows.get(2), "score"), 1e-12);
        assertEquals(-score, value(rows.get(3), "score"), 1e-12);
    }

    @Test void adjustedRankingUsesAdjustedProbabilityWithoutChangingTests() throws IOException {
        Path ordinary = run(0, "dia", TIES, "--seed", "7", "--permutations", "all", "--rank-by", "p");
        Path adjusted = run(0, "dia", TIES, "--seed", "7", "--permutations", "all", "--rank-by", "p-s0");
        for (String file : List.of("results.tsv", "thresholds.tsv"))
            assertEquals(-1L, Files.mismatch(ordinary.resolve(file), adjusted.resolve(file)));
        var rows = table(adjusted, "ranked");
        for (var r : rows)
            assertEquals(value(r, "difference") * value(r, "p_s0"), value(r, "score"), 1e-13);
        assertNotEquals(value(table(ordinary, "ranked").get(0), "score"), value(rows.get(0), "score"), 1e-6);
    }

    @Test void everySeedMatchesItsStandaloneFitAndKeepsSourceOrder() throws IOException {
        Path grid = run(0, "dia", RAW, "--seed", "7", "--permutations", "all", "--imputation-seeds", "21,7,-3");
        var tests = table(grid, "seed-tests");
        var summary = table(grid, "seed-summary");
        var seeds = List.of("7", "21", "-3");
        assertEquals(seeds, column(summary, "seed"));
        assertEquals(IDS.size() * seeds.size(), tests.size());
        for (int i = 0; i < seeds.size(); i++) {
            String seed = seeds.get(i);
            Path single = run(0, "dia", RAW, "--seed", seed, "--permutations", "all", "--rank-by", "p");
            if (i == 0) {
                for (String file : List.of("excluded", "matrix", "imputed", "parameters", "thresholds", "results", "ranked"))
                    assertEquals(-1L, Files.mismatch(single.resolve(file + ".tsv"), grid.resolve(file + ".tsv")), file);
            }
            var part = tests.subList(i * IDS.size(), (i + 1) * IDS.size());
            var results = table(single, "results");
            var ranked = table(single, "ranked");
            assertEquals(IDS, column(part, "protein_id"));
            var total = summary.get(i);
            assertEquals(Boolean.toString(i == 0), total.get("primary"));
            assertEquals("5", total.get("rows"));
            assertEquals("2", total.get("affected"));
            int gains = 0, losses = 0, passes = 0, ranks = 0;
            for (int j = 0; j < IDS.size(); j++) {
                var row = part.get(j);
                var baseline = tests.get(j);
                var direct = results.get(j);
                assertEquals(seed, row.get("seed"));
                assertEquals(Boolean.toString(i == 0), row.get("primary"));
                for (String field : List.of("protein_id", "difference", "p", "p_s0", "statistic", "statistic_s0", "q", "pass"))
                    assertEquals(direct.get(field), row.get(field), field);
                assertEquals(value(direct, "df2"), value(row, "df"));
                var match = ranked.stream().filter(r -> r.get("protein_id").equals(row.get("protein_id")))
                        .findFirst().orElseThrow();
                assertEquals(match.get("score"), row.get("score"));
                assertEquals(match.get("rank"), row.get("rank"));
                if (!baseline.get("rank").equals(row.get("rank"))) ranks++;
                boolean pass = Boolean.parseBoolean(row.get("pass"));
                boolean base = Boolean.parseBoolean(baseline.get("pass"));
                if (pass) passes++;
                if (pass && !base) gains++;
                if (!pass && base) losses++;
            }
            assertEquals("" + passes, total.get("passing"));
            assertEquals("" + gains, total.get("gained"));
            assertEquals("" + losses, total.get("lost"));
            assertEquals("" + ranks, total.get("rank_changes"));
        }
    }

    @Test void stabilityUsesSampleSdAndImputationCountsInTheSelectedOrientation() throws IOException {
        Path out = run(0, "dia", RAW, "--seed", "7", "--permutations", "all", "--imputation-seeds", "17",
                "--rank-by", "p-s0", "--first", "B", "--second", "A");
        var tests = table(out, "seed-tests");
        var stability = table(out, "seed-stability");
        assertEquals(IDS, column(stability, "protein_id"));
        assertEquals(List.of("0", "0", "0", "2", "0"), column(stability, "imputed_first"));
        assertEquals(List.of("0", "0", "0", "0", "1"), column(stability, "imputed_second"));
        for (int i = 0; i < IDS.size(); i++) {
            var a = tests.get(i);
            var b = tests.get(i + IDS.size());
            var row = stability.get(i);
            assertEquals("2", row.get("seeds"));
            for (var t : List.of(a, b))
                assertEquals(value(t, "difference") * value(t, "p_s0"), value(t, "score"), 1e-13);
            for (String field : List.of("difference", "se", "p", "q", "rank")) {
                assertEquals(Math.min(value(a, field), value(b, field)), value(row, "min_" + field), 1e-12);
                assertEquals(Math.max(value(a, field), value(b, field)), value(row, "max_" + field), 1e-12);
            }
            double x = value(a, "difference"), y = value(b, "difference");
            assertEquals((x + y) / 2, value(row, "mean_difference"), 1e-12);
            assertEquals(Math.abs(x - y) / Math.sqrt(2), value(row, "sd_difference"), 1e-12);
            int n = (Boolean.parseBoolean(a.get("pass")) ? 1 : 0) + (Boolean.parseBoolean(b.get("pass")) ? 1 : 0);
            assertEquals("" + n, row.get("passes"));
            assertEquals(n == 2 ? "ALWAYS" : n == 0 ? "NEVER" : "CHANGES", row.get("status"));
            assertEquals(Boolean.toString(x * y < 0), row.get("sign_changed"));
        }
        assertTrue(value(stability.get(3), "sd_difference") > 0);
    }

    @Test void seedListsRequireDistinctSignedIntegerStreamsAndExhaustiveShuffles() throws IOException {
        for (String list : List.of("7", "7,7,8", "11,11", "-7,8", "-11,11", "8,,9", "8,", "1.5", "2147483648"))
            run(2, "dia", RAW, "--seed", "7", "--permutations", "all", "--imputation-seeds", list);
        run(2, "dia", RAW, "--seed", "7", "--permutations", "10", "--imputation-seeds", "8");
        run(2, "dia", RAW, "--permutations", "all", "--imputation-seeds", "7,8");
        run(2, "dia", RAW, "--seed", "7", "--rank-by", "q");
        run(3, "dia", null, "--seed", "7", "--permutations", "all", "--imputation-seeds", "8");
    }

    @Test void rankingAndSeedSweepsAreDiaOnly() throws IOException {
        for (String option : List.of("--rank-by", "--imputation-seeds")) {
            String value = option.equals("--rank-by") ? "p" : "7,8";
            run(2, "ibaq", RAW, "--reference", "A", option, value);
            for (String mode : List.of("ttest", "anova"))
                run(2, mode, RAW, "--permutations", "all", option, value);
        }
    }
}
