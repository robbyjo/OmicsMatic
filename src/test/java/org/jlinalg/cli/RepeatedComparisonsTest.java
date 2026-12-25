/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class RepeatedComparisonsTest {
    @TempDir Path tmp;
    private static final String PAIRS =
            "family\tfirst\tsecond\tn_first\tn_second\testimate\tse\tdf\tt\tp\tadjusted\tlower\tupper\tmethod\tfamily_size";
    private static final String MATCHED = "subject\tA\tB\tvalue\n"
            + "4\tb\tz\t6\n4\tb\ty\t4\n4\tb\tx\t3\n"
            + "5\tb\tx\t5\n5\tb\ty\t5\n5\tb\tz\t8\n"
            + "6\tb\tx\t7\n6\tb\ty\t9\n6\tb\tz\t5\n"
            + "7\tb\tx\t9\n7\tb\ty\t8\n7\tb\tz\t9\n"
            + "1\ta\ty\t4\n1\ta\tx\t1\n1\ta\tz\t2\n"
            + "2\ta\tx\t2\n2\ta\ty\t4\n2\ta\tz\t6\n"
            + "3\ta\tx\t3\n3\ta\ty\t4\n3\ta\tz\t8\n";
    private static final String ONE = "subject\tB\tvalue\n"
            + "1\tx\t1\n1\ty\t3\n1\tz\t5\n2\tx\t2\n2\ty\t6\n2\tz\t1\n3\tx\t3\n3\ty\t1\n3\tz\t5\n";

    private Path run(int code, String data, String... args) throws Exception {
        Path input = data == null ? tmp.resolve("missing.tsv")
                : Files.writeString(Files.createTempFile(tmp, "repeated", ".tsv"), data);
        Path dir = tmp.resolve(UUID.randomUUID().toString());
        var opts = new ArrayList<>(List.of("repeated", "--input", input.toString(), "--out", dir.toString()));
        opts.addAll(List.of(args));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code, FactorialCli.run(opts.toArray(String[]::new), stream, stream), log.toString());
        }
        if (code != 0) {
            String signal = code == 2 ? "FAIL2" : "SKIP3";
            assertTrue(log.toString().contains(signal), log.toString());
            if (Files.exists(dir)) {
                assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(signal));
                try (var paths = Files.list(dir)) {
                    assertFalse(paths.anyMatch(p -> p.toString().endsWith(".tsv")));
                }
            }
        }
        if (code == 0 || Files.exists(dir)) {
            String status = Files.readString(dir.resolve("analysis-status.json")).replaceAll("\\s+", "");
            assertTrue(status.contains("\"exit_code\":" + code), status);
        }
        return dir;
    }

    private static List<Map<String,String>> rows(Path dir, String name, int count) throws Exception {
        var lines = Files.readAllLines(dir.resolve(name));
        assertEquals(count + 1, lines.size(), name);
        if (name.equals("pairs.tsv")) assertEquals(PAIRS, lines.get(0));
        String[] header = lines.get(0).split("\t");
        var data = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1, lines.size())) {
            var row = new HashMap<String,String>();
            String[] fields = line.split("\t", -1);
            assertEquals(header.length, fields.length);
            for (int i = 0; i < fields.length; i++) row.put(header[i], fields[i]);
            data.add(row);
        }
        return data;
    }

    private static Map<String,String> pair(List<Map<String,String>> data, String family, String first, String second) {
        var hits = data.stream().filter(r -> family.equals(r.get("family")) && first.equals(r.get("first"))
                && second.equals(r.get("second"))).toList();
        assertEquals(1, hits.size(), family + " " + first + " " + second);
        assertFalse(hits.get(0).get("method").isBlank());
        return hits.get(0);
    }

    private static void check(Map<String,String> row, String key, double expected) {
        assertEquals(expected, Double.parseDouble(row.get(key)), 1e-9, key + " in " + row);
    }

    @Test void preservesLegacyOmnibusOnly() throws Exception {
        Path normal = run(0, MATCHED);
        Path explicit = run(0, MATCHED, "--design", "matched", "--compare", "none", "--correction", "gg");
        assertFalse(Files.exists(normal.resolve("pairs.tsv")));
        assertFalse(Files.exists(explicit.resolve("pairs.tsv")));
        var table = rows(normal, "anova.tsv", 3);
        assertEquals(table, rows(explicit, "anova.tsv", 3));
        var b = table.stream().filter(r -> "B".equals(r.get("term"))).findFirst().orElseThrow();
        check(b, "error_ss", 244.0 / 9);
        check(b, "error_df", 10);
        assertTrue(Double.parseDouble(b.get("tested_error_df")) < 10);
    }

    @Test void pairedTMatchesRWithStepDownHolmAndPointwiseIntervals() throws Exception {
        // R t.test(paired=TRUE, conf.level=.90) and p.adjust(method="holm") on each group.
        var data = rows(run(0, MATCHED, "--compare", "B-within-A", "--alpha", "0.1"), "pairs.tsv", 6);
        var xy = pair(data, "a", "x", "y");
        check(xy, "n_first", 3);
        check(xy, "n_second", 3);
        check(xy, "estimate", -2);
        check(xy, "se", Math.sqrt(1.0 / 3));
        check(xy, "df", 2);
        check(xy, "t", -Math.sqrt(12));
        check(xy, "p", 0.07417990022744853);
        check(xy, "adjusted", 0.2225397006823456);
        check(xy, "lower", -3.6858544608470476);
        check(xy, "upper", -0.3141455391529521);
        check(xy, "family_size", 3);
        check(pair(data, "a", "x", "z"), "adjusted", 0.2225397006823456);
        check(pair(data, "b", "x", "y"), "df", 3);
    }

    @Test void jointHolmAdjustsAcrossGroupsAndRetainsLabels() throws Exception {
        var data = rows(run(0, MATCHED, "--compare", "B-within-A", "--family", "joint", "--adjust", "holm"),
                "pairs.tsv", 6);
        for (var row : data) check(row, "family_size", 6);
        check(pair(data, "a", "x", "y"), "adjusted", 0.4450794013646912);
        check(pair(data, "a", "x", "z"), "adjusted", 0.5456459681262602);
        check(pair(data, "b", "y", "z"), "adjusted", 1);
    }

    @Test void distinguishesSidakAndStepDownSidak() throws Exception {
        var single = rows(run(0, MATCHED, "--compare", "B-within-A", "--adjust", "sidak"), "pairs.tsv", 6);
        var step = rows(run(0, MATCHED, "--compare", "B-within-A", "--adjust", "holm-sidak"), "pairs.tsv", 6);
        double raw = 0.10912919362525204;
        check(pair(single, "a", "x", "z"), "adjusted", 1 - Math.pow(1 - raw, 3));
        check(pair(step, "a", "x", "z"), "adjusted", 0.2064399144806702);
    }

    @Test void controlIsAlwaysSubtractedAndReducesFamilySize() throws Exception {
        var data = rows(run(0, MATCHED, "--compare", "B-within-A", "--control", "x",
                "--adjust", "bonferroni", "--family", "separate"), "pairs.tsv", 4);
        for (var row : data) {
            assertEquals("x", row.get("second"));
            check(row, "family_size", 2);
        }
        var yx = pair(data, "a", "y", "x");
        check(yx, "estimate", 2);
        check(yx, "adjusted", 2 * 0.07417990022744853);
        check(pair(data, "a", "z", "x"), "estimate", 10.0 / 3);
    }

    @Test void betweenGroupsUsesUnpairedWelchAtEachVisit() throws Exception {
        var data = rows(run(0, MATCHED, "--compare", "A-within-B", "--adjust", "none"), "pairs.tsv", 3);
        var x = pair(data, "x", "a", "b");
        check(x, "family_size", 1);
        check(x, "n_first", 3);
        check(x, "n_second", 4);
        check(x, "estimate", -4);
        check(x, "se", Math.sqrt(2));
        check(x, "df", 216.0 / 53);
        check(x, "p", 0.04640720992647714);
        check(x, "adjusted", 0.04640720992647714);
        check(pair(data, "y", "a", "b"), "df", 3);
    }

    @Test void pooledErrorsDifferForWithinAndBetweenContrasts() throws Exception {
        var within = rows(run(0, MATCHED, "--correction", "none", "--compare", "B-within-A"), "pairs.tsv", 6);
        // Within residual SS is 244/9 on 10 df. The pooled cell SS is 203/3 on 15 df.
        var xy = pair(within, "a", "x", "y");
        check(xy, "df", 10);
        check(xy, "se", Math.sqrt(2 * (244.0 / 90) / 3));
        check(pair(within, "b", "y", "z"), "se", Math.sqrt(2 * (244.0 / 90) / 4));
        var between = rows(run(0, MATCHED, "--correction", "none", "--compare", "A-within-B",
                "--control", "a", "--family", "joint"), "pairs.tsv", 3);
        var x = pair(between, "x", "b", "a");
        check(x, "estimate", 4);
        check(x, "df", 15);
        check(x, "se", Math.sqrt(203.0 / 45 * (1.0 / 3 + 1.0 / 4)));
        check(x, "family_size", 3);
    }

    @Test void oneWayAllowsEqualSubjectMeans() throws Exception {
        // Every subject totals nine. The within-subject residual is positive.
        var out = run(0, ONE, "--design", "one-way", "--compare", "B", "--correction", "none");
        var b = rows(out, "anova.tsv", 1).get(0);
        assertEquals("B", b.get("term"));
        check(b, "df", 2);
        check(b, "error_df", 4);
        check(b, "error_ss", 76.0 / 3);
        check(b, "F", 7.0 / 19);
        var xy = pair(rows(out, "pairs.tsv", 3), "B", "x", "y");
        check(xy, "df", 4);
        check(xy, "se", Math.sqrt(2 * (76.0 / 12) / 3));
    }

    @Test void oneWayPairedControlUsesSubjectDifferences() throws Exception {
        var out = run(0, ONE, "--design", "one-way", "--compare", "B", "--control", "y");
        var data = rows(out, "pairs.tsv", 2);
        var xy = pair(data, "B", "x", "y");
        check(xy, "estimate", -4.0 / 3);
        check(xy, "se", Math.sqrt(28.0 / 9));
        check(xy, "df", 2);
        check(xy, "family_size", 2);
        check(pair(data, "B", "z", "y"), "estimate", 1.0 / 3);
    }

    @Test void rejectsMalformedBlocksAndMissingResponses() throws Exception {
        run(2, MATCHED + "1\ta\tx\t1\n", "--compare", "B-within-A");
        run(2, MATCHED.replace("3\ta\tz\t8\n", ""));
        run(2, MATCHED.replace("1\ta\tx", "1\tb\tx"));
        run(2, ONE + "2\tx\t2\n", "--design", "one-way");
        run(2, ONE.replace("2\ty\t6\n", ""), "--design", "one-way");
        run(2, ONE.replace("2\ty\t6", "2\ty\tNA"), "--design", "one-way");
        run(2, MATCHED, "--design", "one-way");
        run(2, ONE, "--design", "matched");
        assertTrue(Files.exists(run(3, null, "--design", "one-way").resolve("WARNINGS.md")));
    }

    @Test void rejectsUnsupportedDesignsAndComparisons() throws Exception {
        run(2, MATCHED, "--design", "independent");
        for (String comparison : List.of("A", "B", "cells", "other"))
            run(2, MATCHED, "--compare", comparison);
        for (String comparison : List.of("A-within-B", "B-within-A"))
            run(2, ONE, "--design", "one-way", "--compare", comparison);
        run(2, MATCHED, "--compare", "A-within-B", "--family", "unknown");
        run(2, MATCHED, "--compare", "B-within-A", "--adjust", "unknown");
        run(2, MATCHED, "--compare", "A-within-B", "--alpha", "0");
    }

    @Test void requiresExistingControlInTheComparedFactor() throws Exception {
        run(2, MATCHED, "--compare", "A-within-B", "--control", "x");
        run(2, MATCHED, "--compare", "B-within-A", "--control", "unknown");
        run(2, ONE, "--design", "one-way", "--compare", "B", "--control", "");
        run(2, ONE, "--design", "one-way", "--compare", "B", "--control");
    }

    @Test void rejectsOptionsWithoutComparisons() throws Exception {
        run(2, MATCHED, "--compare", "none", "--adjust", "none");
        run(2, MATCHED, "--family", "separate");
        run(2, MATCHED, "--control", "a");
        run(2, MATCHED, "--alpha", "0.1");
    }

    @Test void rejectsDegenerateErrorsWithoutPartialTables() throws Exception {
        String unchanged = "subject\tB\tvalue\n1\tx\t1\n1\ty\t2\n2\tx\t3\n2\ty\t4\n";
        run(2, unchanged, "--design", "one-way");
        String constantPair = ONE.replace("1\ty\t3", "1\ty\t2").replace("2\ty\t6", "2\ty\t3")
                .replace("3\ty\t1", "3\ty\t4");
        run(0, constantPair, "--design", "one-way");
        run(2, constantPair, "--design", "one-way", "--compare", "B");
    }

    @Test void checksDunnettControlAndScope() throws Exception {
        run(2, ONE, "--design", "one-way", "--compare", "B", "--adjust", "dunnett");
        run(2, MATCHED, "--compare", "A-within-B", "--control", "b", "--adjust", "dunnett");
        run(2, MATCHED, "--compare", "B-within-A", "--control", "x",
                "--family", "joint", "--adjust", "dunnett");
        Path one = run(0, ONE, "--design", "one-way", "--compare", "B",
                "--control", "y", "--adjust", "dunnett");
        assertTrue(Files.readString(one.resolve("WARNINGS.md")).contains("approximation"));
        assertEquals(3, Files.readAllLines(one.resolve("pairs.tsv")).size());
        Path pooled = run(0, MATCHED, "--correction", "none", "--compare", "B-within-A",
                "--adjust", "dunnett", "--control", "x");
        assertEquals(5, Files.readAllLines(pooled.resolve("pairs.tsv")).size());
    }

    @Test void dunnettTwoSidedReferenceAndMarginalLimits() {
        assertEquals(1, RepeatedDunnett.tail(3, 42, 0));
        assertEquals(0.05, RepeatedDunnett.tail(1, 1, 12.7062047361747), 1e-12);
        // Independent R integration for the first P034 contrast.
        assertEquals(0.00084965614820298673, RepeatedDunnett.tail(3,78,3.7918943070375324), 2e-13);
        assertEquals(2.3988841744410383, RepeatedDunnett.critical(3,73,0.05), 2e-10);
        for (int m : List.of(2, 5)) {
            double cutoff = RepeatedDunnett.critical(m, 9, 0.01);
            assertEquals(0.01, RepeatedDunnett.tail(m, 9, cutoff), 2e-11);
            double single = RepeatedDunnett.tail(1, 107, 24);
            double adjusted = RepeatedDunnett.tail(m, 107, 24);
            assertTrue(single > 0 && adjusted >= single && adjusted <= single*m);
        }
    }
}
