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

/** Numerical controls from R 4.6.1 glm(y ~ 0 + g, weights=1/se^2) and glm(y ~ 1, weights=1/se^2).
 * Wald intervals use qt(.975, df.residual(model)) or qnorm(.975) for dispersion one. */
final class RStatsGroupEffectsTest {
    private static final String RAW = """
            trait\tg\ty\tse\tw
            L\tB\t1\t1\t1
            L\tA\t-2\t.5\t4
            L\tC\t7\t1\t1
            L\tA\t4\t2\t.25
            L\tB\t3\t.5\t4
            L\tB\t8\t1\t1
            L\tC\t9\t2\t.25
            L\tC\t5\t.5\t4
            """;
    private static final String HEADER = "stratum\tgroup\tn\testimate\tse\n";
    private static final String SUMMARY = HEADER + "X\tA\t7\t-3\t1.5\nY\tA\t2\t0\t.25\nX\tB\t3\t1\t.5\n";
    @TempDir Path dir;
    private int attempt;

    private Path run(int expected, String op, String data, String... options) throws IOException {
        String key = "run" + ++attempt;
        Path input = dir.resolve(key + ".tsv"), out = dir.resolve(key);
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of(op, "--input", input.toString(), "--out", out.toString()));
        if (op.equals("group-anova"))
            Collections.addAll(args, "--response", "y", "--group", "g", "--strata", "trait");
        Collections.addAll(args, options);
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            int actual = RStatsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, actual, log.toString(UTF_8));
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"), log.toString(UTF_8));
            for (String name : List.of("effects", "pooled", "anova", "groups"))
                assertFalse(Files.exists(out.resolve(name + ".tsv")), name);
        }
        return out;
    }

    private static List<CSVRecord> read(Path out, String name) throws IOException {
        try (var reader = Files.newBufferedReader(out.resolve(name + ".tsv"));
             var parser = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)) {
            if (name.equals("effects") || name.equals("pooled"))
                assertEquals(List.of("stratum", "group", "n", "estimate", "standard_error", "reference", "df",
                        "statistic", "p_value", "neg_log10_p", "lower_95", "upper_95", "status"), parser.getHeaderNames());
            return parser.getRecords();
        }
    }

    private static CSVRecord one(List<CSVRecord> rows, String stratum, String group) {
        var hits = rows.stream().filter(r -> stratum.equals(r.get("stratum")) && group.equals(r.get("group"))).toList();
        assertEquals(1, hits.size(), stratum + "/" + group);
        return hits.get(0);
    }

    private static void check(CSVRecord row, String key, double expected) {
        double tolerance = expected == 0 ? 1e-13 : 2e-10 * Math.abs(expected);
        assertEquals(expected, Double.parseDouble(row.get(key)), tolerance, key);
    }

    private static void tested(CSVRecord row, int n, int df) {
        assertEquals("tested", row.get("status"));
        check(row, "n", n);
        if (df > 0) {
            assertEquals("t", row.get("reference"));
            check(row, "df", df);
        } else {
            assertEquals("normal", row.get("reference"));
            assertEquals("NA", row.get("df"));
        }
    }

    @Test void residualDispersionUsesTheAppropriateModelEvenForChiSquareAnova() throws IOException {
        Path out = run(0, "group-anova", RAW + "L\tC\t999\tNA\t1\n",
                "--se", "se", "--test", "Chisq", "--effects", "true");
        var anova = read(out, "anova").get(0);
        check(anova, "missing_rows", 1);
        check(anova, "null_deviance", 169.5685483870968);
        check(anova, "residual_deviance", 42.25630252100841);
        check(anova, "df_residual", 5);
        var rows = read(out, "effects");
        assertEquals(3, rows.size());
        var a = one(rows, "L", "A");
        tested(a, 2, 5);
        check(a, "estimate", -1.647058823529412);
        check(a, "standard_error", 1.410153141804666);
        check(a, "statistic", -1.167999967309623);
        check(a, "p_value", .2954660206724854);
        check(a, "neg_log10_p", .5294924568570192);
        check(a, "lower_95", -5.271972875317966);
        check(a, "upper_95", 1.977855228259142);
        check(one(rows, "L", "B"), "p_value", .031920257675859966);
        check(one(rows, "L", "C"), "p_value", .007079768252925737);
        var pooled = one(read(out, "pooled"), "L", "all");
        tested(pooled, 8, 7);
        check(pooled, "estimate", 2.790322580645161);
        check(pooled, "standard_error", 1.250137498012269);
        check(pooled, "statistic", 2.232012546685306);
        check(pooled, "p_value", .06079007925277723);
        check(pooled, "neg_log10_p", 1.216167290420109);
        check(pooled, "lower_95", -.1657828649801751);
        check(pooled, "upper_95", 5.746428026270499);
    }

    @Test void fixedUnitDispersionUsesNormalTailsAndPrecisionWeights() throws IOException {
        Path out = run(0, "group-anova", RAW, "--se", "se", "--test", "Chisq", "--dispersion", "1",
                "--effects", "true");
        var b = one(read(out, "effects"), "L", "B");
        tested(b, 3, 0);
        check(b, "estimate", 3.5);
        check(b, "standard_error", .4082482904638631);
        check(b, "statistic", 8.573214099741124);
        check(b, "p_value", 1.006361634664854e-17);
        check(b, "neg_log10_p", 16.997245928110001);
        check(b, "lower_95", 2.699848053940782);
        check(b, "upper_95", 4.300151946059219);
        var pooled = one(read(out, "pooled"), "L", "all");
        tested(pooled, 8, 0);
        check(pooled, "standard_error", .254000254000381);
        check(pooled, "p_value", 4.48692212668654e-28);
        check(pooled, "lower_95", 2.292491230740389);
        check(pooled, "upper_95", 3.288153930549934);
    }

    @Test void suppliedWeightsAndSEsAgreeAndExtraTablesAreOptIn() throws IOException {
        Path standard = run(0, "group-anova", RAW, "--weight", "w");
        assertFalse(Files.exists(standard.resolve("pooled.tsv")));
        assertFalse(Files.exists(standard.resolve("effects.tsv")));
        Path bySE = run(0, "group-anova", RAW, "--se", "se", "--effects", "true");
        for (String file : List.of("anova.tsv", "groups.tsv"))
            assertEquals(Files.readString(standard.resolve(file)), Files.readString(bySE.resolve(file)));
        var b = one(read(bySE, "effects"), "L", "B");
        tested(b, 3, 5);
        check(b, "p_value", .031920257675859966);
    }

    @Test void saturatedAndZeroWithinGroupVarianceDoNotInventCoefficientTests() throws IOException {
        String data = "trait\tg\ty\nsaturated\tA\t1\nsaturated\tB\t3\n"
                + "flat\tA\t-2\nflat\tB\t2\nflat\tA\t-2\nflat\tB\t2\n";
        Path out = run(0, "group-anova", data, "--effects", "true");
        var rows = read(out, "effects");
        assertEquals(4, rows.size());
        for (var row : rows) {
            assertNotEquals("tested", row.get("status"));
            for (String key : List.of("statistic", "p_value", "neg_log10_p", "lower_95", "upper_95"))
                assertEquals("NA", row.get(key), key);
        }
        var pooled = read(out, "pooled");
        tested(one(pooled, "saturated", "all"), 2, 1);
        tested(one(pooled, "flat", "all"), 4, 3);
        check(one(pooled, "flat", "all"), "p_value", 1);
    }

    @Test void summariesKeepReportedErrorsAndReconstructResidualDegreesByStratum() throws IOException {
        Path out = run(0, "group-summary", SUMMARY, "--reference", "t");
        for (String file : List.of("anova.tsv", "groups.tsv", "pooled.tsv"))
            assertFalse(Files.exists(out.resolve(file)), file);
        var rows = read(out, "effects");
        assertEquals(3, rows.size());
        var a = one(rows, "X", "A");
        tested(a, 7, 8);
        check(a, "estimate", -3);
        check(a, "standard_error", 1.5);
        check(a, "statistic", -2);
        check(a, "p_value", .08051623795726262);
        check(a, "lower_95", -3 - 1.5 * 2.306004135204166);
        check(a, "upper_95", -3 + 1.5 * 2.306004135204166);
        var b = one(rows, "X", "B");
        tested(b, 3, 8);
        check(b, "p_value", .08051623795726262);
        var other = one(rows, "Y", "A");
        tested(other, 2, 1);
        check(other, "p_value", 1);
        check(other, "neg_log10_p", 0);
    }

    @Test void normalSummaryRetainsLogProbabilityAfterOrdinaryTailUnderflow() throws IOException {
        String data = SUMMARY + "X\tC\t1\t-40\t1\n";
        Path out = run(0, "group-summary", data, "--reference", "normal");
        var rows = read(out, "effects");
        var a = one(rows, "X", "A");
        tested(a, 7, 0);
        check(a, "p_value", .04550026389635842);
        check(a, "lower_95", -3 - 1.5 * 1.959963984540054);
        check(a, "upper_95", -3 + 1.5 * 1.959963984540054);
        var c = one(rows, "X", "C");
        tested(c, 1, 0);
        check(c, "statistic", -40);
        assertEquals(0.0, Double.parseDouble(c.get("p_value")));
        // -(log(2) + pnorm(-40, log.p=TRUE)) / log(10)
        check(c, "neg_log10_p", 349.13597646368186);
    }

    @Test void summaryTWithNoResidualDegreesOfFreedomDoesNotFallBackToNormal() throws IOException {
        Path out = run(0, "group-summary", HEADER + "X\tA\t1\t-2\t.5\nX\tB\t1\t3\t.25\n",
                "--reference", "t");
        var rows = read(out, "effects");
        assertEquals(2, rows.size());
        for (var row : rows) {
            assertNotEquals("tested", row.get("status"));
            assertEquals("NA", row.get("p_value"));
            assertEquals("NA", row.get("lower_95"));
            assertEquals("NA", row.get("upper_95"));
        }
    }

    @Test void rejectsAmbiguousOrUnrepresentablePrecisionWeights() throws IOException {
        run(2, "group-anova", RAW, "--se", "se", "--weight", "w");
        for (String invalid : List.of("0", "-1", "1e-240", "1e240", "Inf", "bad"))
            run(2, "group-anova", RAW + "L\tB\t1\t" + invalid + "\t1\n", "--se", "se", "--effects", "true");
    }

    @Test void summaryRequiresTheReferenceUniqueKeysAndValidMeasurements() throws IOException {
        run(3, "group-summary", null, "--reference", "t");
        run(2, "group-summary", SUMMARY);
        run(2, "group-summary", SUMMARY, "--reference", "F");
        run(2, "group-summary", SUMMARY + "X\tA\t8\t5\t.4\n", "--reference", "normal");
        run(2, "group-summary", SUMMARY.replace("\testimate\t", "\tother\t"), "--reference", "t");
        for (String invalid : List.of("0", "-1", "1.5"))
            run(2, "group-summary", SUMMARY + "X\tC\t" + invalid + "\t3\t.3\n", "--reference", "t");
        for (String invalid : List.of("0", "-2", "bad", "Infinity"))
            run(2, "group-summary", SUMMARY + "X\tC\t5\t2\t" + invalid + "\n", "--reference", "normal");
    }
}
