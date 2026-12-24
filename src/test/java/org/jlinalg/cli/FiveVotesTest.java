/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class FiveVotesTest {
    @TempDir Path dir;
    private static final String HEADER = "genome_build\tchrom\tpos\tref\talt\tgene\ttranscript\tconsequence\t"
            + "SIFT_pred\tPolyphen2_HDIV_pred\tPolyphen2_HVAR_pred\tLRT_pred\tMutationTaster_pred\taaf\talt_count\n";
    private static final String FIVE = "1\t1\t1\t1\t1";
    private static final String ZERO = "0\t0\t0\t0\t0";
    private static final String METHODS = "p152-methods";

    private static String variant(int pos, String calls, String aaf, int count) {
        return "GRCh38\t1\t" + pos + "\tA\tG\tG1\tT1\tmissense_variant\t" + calls
                + "\t" + aaf + "\t" + count + "\n";
    }

    private Path run(int expected, String data, String profile, String calls, String... options) throws IOException {
        Path input = dir.resolve("input.tsv");
        if (data != null) Files.writeString(input, HEADER + data);
        Path output = dir.resolve("run-" + UUID.randomUUID());
        var args = new ArrayList<>(List.of("five", "--input", input.toString(), "--build", "GRCh38",
                "--profile", profile, "--calls", calls, "--out", output.toString()));
        args.addAll(List.of(options));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer, true, StandardCharsets.UTF_8)) {
            assertEquals(expected, MissenseVotes.run(args.toArray(String[]::new), log, log),
                    () -> buffer.toString(StandardCharsets.UTF_8));
        }
        if (expected != 0) {
            String reason = Files.readString(output.resolve("WARNINGS.md"));
            assertTrue(reason.contains(expected == 3 ? "SKIP3" : "FAIL2"), reason);
            assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
            assertFalse(Files.exists(output.resolve("rows.tsv")));
            assertFalse(Files.exists(output.resolve("memberships.tsv")));
        }
        return output;
    }

    private static String select(List<String> header, String[] row, String names) {
        var result = new StringJoiner(" ");
        for (String name : names.split(" ")) {
            int column = header.indexOf(name);
            assertTrue(column >= 0, "Missing column " + name);
            result.add(row[column]);
        }
        return result.toString();
    }

    private static Map<String, String> table(Path out, String file, String key, String columns) throws IOException {
        var lines = Files.readAllLines(out.resolve(file));
        var header = Arrays.asList(lines.get(0).split("\t", -1));
        var result = new LinkedHashMap<String, String>();
        for (String line : lines.subList(1, lines.size())) {
            String[] row = line.split("\t", -1);
            assertEquals(header.size(), row.length, line);
            assertNull(result.put(select(header, row, key), select(header, row, columns)), line);
        }
        return result;
    }

    private static Map<String, String> scores(Path out) throws IOException {
        return table(out, "rows.tsv", "source_line", "min_positive max_positive class");
    }

    private static Map<String, String> masks(Path out, String columns) throws IOException {
        return table(out, "memberships.tsv", "source_line bin", columns);
    }

    @Test void methodsIncludesExactThresholdAndUsesCountForSingleton() throws IOException {
        Path out = run(0, variant(10, FIVE, "0.005", 2) + variant(11, FIVE, "0.0001", 1), METHODS, "binary");
        var bins = masks(out, "five any plof_five plof_any");
        assertEquals(10, bins.size());
        for (String bin : List.of("LE_0.01", "LE_0.005", "LE_0.001", "LE_0.0001", "SINGLETON")) {
            assertEquals("1 1 1 1", bins.get("3 " + bin), bin);
            assertEquals(Set.of("LE_0.01", "LE_0.005").contains(bin) ? "1 1 1 1" : "0 0 0 0",
                    bins.get("2 " + bin), bin);
        }
    }

    @Test void resultsUsesStrictFrequencyThresholds() throws IOException {
        Path out = run(0, variant(10, FIVE, "0.00001", 2), "p152-results", "binary");
        assertEquals(Map.of("2 LT_0.01", "1", "2 LT_0.001", "1", "2 LT_0.0001", "1",
                "2 LT_0.00001", "0", "2 SINGLETON", "0"), masks(out, "five"));
    }

    @Test void p127ProfilesKeepDistinctBinsAndExplicitAllInterpretation() throws IOException {
        String data = variant(10, FIVE, "0.001", 2) + variant(11, ZERO, "0.001", 2);
        Path regenie = run(0, data, "p127-regenie", "binary", "--p127-all", "zero");
        Path meta = run(0, data, "p127-meta", "binary", "--p127-all", "inclusive");
        String columns = "five any all plof_all";
        var zero = masks(regenie, columns);
        var inclusive = masks(meta, columns);
        assertEquals(8, zero.size());
        assertEquals(10, inclusive.size());
        assertFalse(zero.containsKey("2 LT_0.005"));
        assertEquals("1 1 0 0", zero.get("2 LT_0.01"));
        assertEquals("0 0 1 1", zero.get("3 LT_0.01"));
        assertEquals("1 1 1 1", inclusive.get("2 LT_0.005"));
        assertEquals("0 0 1 1", inclusive.get("3 LT_0.005"));
        assertEquals("0 0 0 0", inclusive.get("2 LT_0.001"));
    }

    @Test void partialCallsBoundEachMaskIndependently() throws IOException {
        String data = variant(10, "1\t1\t1\t1\t.", "0.005", 2) + variant(11, "0\t0\t0\t.\t0", "0.005", 2);
        Path out = run(0, data, METHODS, "binary");
        assertEquals(Map.of("2", "4 5 UNRESOLVED", "3", "0 1 UNRESOLVED"), scores(out));
        var bins = masks(out, "five any plof_five plof_any");
        assertEquals("NA 1 NA 1", bins.get("2 LE_0.01"));
        assertEquals("0 NA 0 NA", bins.get("3 LE_0.01"));
        assertEquals("0 0 0 0", bins.get("2 LE_0.001"));
    }

    @Test void dbnsfpSeparatesBothPolyphenModelsAndTreatsUnknownLrtAsUnresolved() throws IOException {
        String data = variant(10, "D\tD\tP\tD\tA", "0.001", 2) + variant(11, "D\tP\tD\tU\tD", "0.001", 2)
                + variant(12, "T\tB\tB\tN\tP", "0.001", 2) + variant(13, "T\tB\tB\tN\tN", "0.001", 2);
        var d = scores(run(0, data, METHODS, "dbnsfp", "--polyphen", "d"));
        var dp = scores(run(0, data, METHODS, "dbnsfp", "--polyphen", "dp"));
        assertEquals("4 4 SOME", d.get("2"));
        assertEquals(Map.of("2", "5 5 FIVE", "3", "4 5 UNRESOLVED", "4", "0 0 ZERO", "5", "0 0 ZERO"), dp);
    }

    @Test void nonMissenseRowsOnlyContributeToApplicableMasks() throws IOException {
        String row = variant(10, ".\t.\t.\t.\t.", "0.001", 2);
        String data = row.replace("missense_variant", "stop_gained")
                + row.replace("missense_variant", "synonymous_variant").replace("\t10\t", "\t11\t");
        Path out = run(0, data, METHODS, "binary");
        assertEquals(Map.of("2", "PLOF", "3", "OTHER"), table(out, "rows.tsv", "source_line", "class"));
        var bins = masks(out, "plof five any all plof_five plof_any plof_all");
        assertEquals("1 0 0 0 1 1 1", bins.get("2 LE_0.001"));
        assertEquals("0 0 0 0 0 0 0", bins.get("3 LE_0.001"));
    }

    @Test void sameAlleleCanHaveDistinctCallsForDifferentGenesButOneTranscriptPerGene() throws IOException {
        String first = variant(10, FIVE, "0.001", 2);
        String second = variant(10, ZERO, "0.001", 2).replace("G1\tT1", "G2\tT2");
        Path out = run(0, first + second, METHODS, "binary");
        assertEquals(Map.of("2", "G1 T1 FIVE", "3", "G2 T2 ZERO"),
                table(out, "rows.tsv", "source_line", "gene transcript class"));
        run(2, first + first, METHODS, "binary");
        run(2, first + first.replace("T1", "T2"), METHODS, "binary");
    }

    @Test void ambiguousCallAndMaskPoliciesRequireAnExplicitChoice() throws IOException {
        run(2, variant(10, FIVE, "0.001", 2), "p127-regenie", "binary");
        run(2, variant(10, "D\tP\tD\tN\tA", "0.001", 2), METHODS, "dbnsfp");
    }

    @Test void invalidLaterRowsLeaveNoPartialTables() throws IOException {
        String first = variant(10, FIVE, "0.001", 2);
        String second = variant(11, FIVE, "0.001", 2);
        for (String invalid : List.of(second.replace("GRCh38", "GRCh37"), second.replace("0.001", "1.1"),
                second.replace(FIVE, "1\t0\tD\t1\t0"), variant(11, FIVE, "0.001", -1))) {
            run(2, first + invalid, METHODS, "binary");
        }
    }

    @Test void missingInputSkipsAndDoesNotPublishTables() throws IOException {
        run(3, null, METHODS, "binary");
    }
}
