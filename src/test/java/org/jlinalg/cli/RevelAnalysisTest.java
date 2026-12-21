/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RevelAnalysisTest {
    @TempDir Path dir;
    private static final String ROUTE = "id\tgene\tconsequence\trevel\tcadd_phred";
    private static final String CASES = "unit\tlabel\tscore\n";
    private static final String COUNTS = "phenotype\tmodel\ta\tb\tc\td\n";

    private String run(int expected, String... args) throws IOException {
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            int status = RevelAnalysis.run(args, stream, stream);
            String text = messages.toString(StandardCharsets.UTF_8);
            assertEquals(expected, status, () -> Arrays.toString(args) + "\n" + text);
            return text;
        }
    }

    private Path analyze(int expected, String mode, String input, String... options) throws IOException {
        Path file = dir.resolve("input.tsv");
        if (input != null) Files.writeString(file, input);
        Path out = dir.resolve("results-" + UUID.randomUUID());
        var args = new ArrayList<>(List.of(mode, "--input", file.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        run(expected, args.toArray(String[]::new));
        if (expected != 0) {
            String warnings = Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(warnings.contains(expected == 3 ? "SKIP3" : "FAIL2"), warnings);
            for (String table : List.of("route.tsv", "metrics.tsv", "precision-recall.tsv", "odds.tsv", "pairwise.tsv"))
                assertFalse(Files.exists(out.resolve(table)), table);
        }
        return out;
    }

    @Test void helpListsAllOperationsAndMissingInputSkips() throws IOException {
        String help = run(0, "--help");
        for (String mode : List.of("route", "benchmark", "severity-odds"))
            assertTrue(help.contains(mode), help);
        analyze(3, "route", null);
    }

    @Test void routeUsesExactInclusiveCutoffsAndKeepsRawEvidenceAcrossGenes() throws IOException {
        // The two values just below the cutoffs round to the cutoffs as doubles.
        List<String> rows = List.of(
                "a\tG\tmissense_variant\t0.773\t0",
                "a\tH\tstart_lost\t0\t28.100",
                "b\tG\tstop_lost\t0.772999999999999999\t28.099999999999999999",
                "c\tG\tinframe_insertion\t1\t30",
                "d\tG\tinframe_deletion\tNA\t28.1",
                "e\tG\tsynonymous_variant\t0.9\t40",
                "f\tG\tother\t.\t0");
        List<String> flags = List.of("1\t0\tpass", "0\t1\tpass", "0\t0\tbelow", "1\t1\tpass",
                "NA\t1\tpass", "1\t1\tineligible", "NA\t0\tineligible");
        Path out = analyze(0, "route", ROUTE + "\n" + String.join("\n", rows) + "\n");
        var result = Files.readAllLines(out.resolve("route.tsv"));
        assertEquals(ROUTE + "\trevel_pass\tcadd_pass\troute", result.get(0));
        assertEquals(rows.size() + 1, result.size());
        for (int i = 0; i < rows.size(); i++)
            assertEquals(rows.get(i) + "\t" + flags.get(i), result.get(i + 1));
    }

    @Test void missingEvidenceIsUnresolvedUnlessTheOtherScorePasses() throws IOException {
        String input = ROUTE + "\na\tG\tmissense_variant\t0.773\t-\n"
                + "b\tG\tmissense_variant\t.\t28\n"
                + "c\tG\tmissense_variant\t0.772\t\n"
                + "d\tG\tmissense_variant\tNA\tNA\n";
        Path out = analyze(0, "route", input);
        var result = Files.readAllLines(out.resolve("route.tsv"));
        assertTrue(result.get(1).endsWith("\t1\tNA\tpass"));
        assertTrue(result.get(2).endsWith("\tNA\t0\tunresolved"));
        assertTrue(result.get(3).endsWith("\t0\tNA\tunresolved"));
        assertTrue(result.get(4).endsWith("\tNA\tNA\tunresolved"));
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void badLaterRowRollsBackRouteIncludingDuplicateVariantGene() throws IOException {
        String first = ROUTE + "\na\tG\tmissense_variant\t0.9\t20\n";
        for (String bad : List.of("a\tG\tmissense_variant\t0.9\t20",
                "b\tG\tmissense\t0.9\t20", "b\tG\tmissense_variant&start_lost\t0.9\t20",
                "b\tG\tmissense_variant\t1.000000000000000001\t30", "b\tG\tmissense_variant\t-0.1\t30",
                "b\tG\tmissense_variant\t1\t-1", "b\tG\tmissense_variant\t0.5;0.9\t20",
                "b\tG\tmissense_variant\t0.5"))
            analyze(2, "route", first + bad + "\n");
    }

    @Test void benchmarkUsesUnitMaximaAndRetainsAllTiedControlsAtTheCap() throws IOException {
        String rows = CASES + "a\t1\t0.95\na\t1\t0.2\nb\t1\t0.8\nc\t0\t0.8\n"
                + "d\t1\t0.8\ne\t0\t0.3\nf\t1\tNA\n";
        Path out = analyze(0, "benchmark", rows, "--score", "score", "--label", "label",
                "--unit", "unit", "--max-positives", "2");
        String[] metrics = Files.readAllLines(out.resolve("metrics.tsv")).get(1).split("\t");
        assertArrayEquals(new String[]{"all", "6", "1", "3", "2"}, Arrays.copyOf(metrics, 5));
        assertEquals(5d / 6, Double.parseDouble(metrics[5]), 1e-14);
        assertEquals(5d / 6, Double.parseDouble(metrics[6]), 1e-14);
        assertEquals("2", metrics[7]);
        assertEquals(7d / 8, Double.parseDouble(metrics[8]), 1e-14);
        assertEquals(5d / 6, Double.parseDouble(metrics[9]), 1e-14);
        var curve = Files.readAllLines(out.resolve("precision-recall.tsv"));
        assertEquals(4, curve.size());
        assertArrayEquals(new String[]{"all", "0.8", "3", "1"}, Arrays.copyOf(curve.get(2).split("\t"), 4));
    }

    @Test void benchmarkRejectsRanksReusedColumnsConflictingLabelsAndBadScores() throws IOException {
        String valid = CASES + "a\t1\t1\nb\t0\t0\n";
        analyze(2, "benchmark", valid.replace("score", "REVEL_rankscore"), "--score", "REVEL_rankscore", "--label", "label");
        analyze(2, "benchmark", valid, "--score", "label", "--label", "label");
        analyze(2, "benchmark", valid, "--score", "score", "--label", "label", "--unit", "score");
        analyze(2, "benchmark", valid + "a\t0\t0.2\n", "--score", "score", "--label", "label", "--unit", "unit");
        for (String value : List.of("-0.01", "1.01", "Infinity", "0.1;0.9"))
            analyze(2, "benchmark", valid + "c\t0\t" + value + "\n", "--score", "score", "--label", "label");
        analyze(2, "benchmark", valid, "--score", "score", "--label", "label", "--max-positives", "2");
    }

    @Test void severityOddsPreservesTheContrastAndLeavesZeroCellsUndefined() throws IOException {
        Path out = analyze(0, "severity-odds", COUNTS + "onset\tREVEL\t8\t2\t4\t6\n"
                + "onset\tpopEVE\t4\t4\t4\t4\nother\tREVEL\t0\t1\t2\t3\n");
        var odds = Files.readAllLines(out.resolve("odds.tsv"));
        assertEquals(6, Double.parseDouble(odds.get(1).split("\t")[6]), 1e-12);
        assertEquals("", odds.get(3).split("\t", -1)[6]);
        var pairs = Files.readAllLines(out.resolve("pairwise.tsv"));
        assertEquals(6, pairs.size());
        String[] pair = pairs.get(2).split("\t");
        assertArrayEquals(new String[]{"onset", "REVEL", "popEVE"}, Arrays.copyOf(pair, 3));
        assertEquals(Math.log(6) / Math.sqrt(1d / 8 + 0.5 + 0.25 + 1d / 6 + 1), Double.parseDouble(pair[3]), 1e-14);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void severityOddsRequiresRevelForEveryPhenotype() throws IOException {
        String first = COUNTS + "onset\tREVEL\t8\t2\t4\t6\n";
        analyze(2, "severity-odds", first + "other\tpopEVE\t4\t4\t4\t4\n");
        analyze(2, "severity-odds", first + "onset\tREVEL\t8\t2\t4\t6\n");
        analyze(2, "severity-odds", first + "other\tREVEL\t8\t2\t-1\t6\n");
    }
}
