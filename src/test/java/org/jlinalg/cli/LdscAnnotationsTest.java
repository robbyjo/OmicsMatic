/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class LdscAnnotationsTest {
    @TempDir Path dir;
    private int sequence;
    private static final String PREFIX = "family\tfamily_size\ttrait\tannotation\t";
    private static final String COEF = PREFIX + "coefficient\tcoefficient_se\n";
    private static final String Z = PREFIX + "coefficient_z\n";
    private static final String P = PREFIX + "enrichment_p\n";
    private static final String LOG = PREFIX + "enrichment_p\tenrichment_log_p\n";
    private static final String[] COLUMNS = ("family family_size trait annotation test correction alpha "
            + "z p log_p adjusted_p log_adjusted_p significant").split(" ");

    private Path run(String data, String test, String correction, int expected, String... extra) throws IOException {
        Path input = dir.resolve("source table " + (++sequence) + ".tsv");
        if (data != null) Files.writeString(input, data);
        Path out = dir.resolve("analysis " + sequence);
        var args = new ArrayList<>(List.of("annotations", "--input", input.toString(),
                "--test", test, "--correction", correction, "--out", out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = LdscToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        for (String name : List.of("tests.tsv", "families.tsv"))
            assertEquals(expected == 0, Files.isRegularFile(out.resolve(name)), name);
        if (expected != 0) {
            String diagnostic = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(diagnostic), bytes.toString(UTF_8));
            if (Files.exists(out)) {
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(diagnostic));
                assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
            }
        }
        return out;
    }

    private static List<Map<String,String>> rows(Path out, int families) throws IOException {
        assertEquals(families + 1, Files.readAllLines(out.resolve("families.tsv")).size());
        try (var tests = AnalysisFileSupport.open(out.resolve("tests.tsv"), COLUMNS)) {
            assertEquals(List.of(COLUMNS), tests.getHeaderNames());
            var result = new ArrayList<Map<String,String>>();
            for (var row : tests) {
                assertTrue(row.isConsistent());
                result.add(row.toMap());
            }
            return result;
        }
    }

    private static double value(Map<String,String> row, String name) {
        return Double.parseDouble(row.get(name));
    }

    private static void check(Map<String,String> row, double p, double adjusted, boolean significant) {
        assertEquals(p, value(row, "p"), 2e-14);
        assertEquals(Math.log(p), value(row, "log_p"), 2e-13);
        assertEquals(adjusted, value(row, "adjusted_p"), 2e-14);
        assertEquals(Math.log(adjusted), value(row, "log_adjusted_p"), 2e-13);
        assertEquals(Boolean.toString(significant), row.get("significant"));
    }

    @Test void coefficientUsesAnUpperNormalTailAndBonferroniCapsAtOne() throws IOException {
        String table = PREFIX + "coefficient\tcoefficient_se\tenrichment_p\tnote\n"
                + "Brain\t2\tSCZ\tAstro\t2.5\t1.25\t0.9\ttop\n"
                + "Brain\t2\tSCZ\tMicro\t-6\t3\t0.001\tother\n";
        var data = rows(run(table, "coefficient", "bonferroni", 0), 1);
        assertEquals(2, data.size());
        for (var row : data) {
            assertEquals("coefficient", row.get("test"));
            assertEquals("bonferroni", row.get("correction"));
            assertEquals(.05, value(row, "alpha"));
        }
        assertEquals(2.0, value(data.get(0), "z"));
        assertEquals(-2.0, value(data.get(1), "z"));
        check(data.get(0), .022750131948179207, .045500263896358414, true);
        check(data.get(1), .9772498680518208, 1, false);
    }

    @Test void interleavedFamiliesKeepInputOrderAndTiesUseTheBhReverseMinimum() throws IOException {
        String table = P + "Group\t6\tBMI\tA\t0.20\n"
                + "group\t2\tBMI\tX\t0.015\n"
                + "Group\t6\tBMI\tB\t0.01\n"
                + "Group\t6\tBMI\tb\t0.01\n"
                + "Group\t6\tBMI\tC\t0.049\n"
                + "group\t2\tBMI\tY\t0.50\n"
                + "Group\t6\tBMI\tD\t0.025\n"
                + "Group\t6\tBMI\tE\t0.026\n";
        var data = rows(run(table, "enrichment", "bh", 0), 2);
        // The last two rows rank 3 and 4 in Group. The fourth rank lowers .050 to .039.
        double[] p = {.2, .015, .01, .01, .049, .5, .025, .026};
        double[] adjusted = {.2, .03, .03, .03, .0588, .5, .039, .039};
        assertEquals(p.length, data.size());
        for (int i = 0; i < p.length; i++) {
            var row = data.get(i);
            boolean minor = i == 1 || i == 5;
            assertEquals(minor ? "group" : "Group", row.get("family"));
            assertEquals(minor ? "2" : "6", row.get("family_size"));
            assertEquals("BMI", row.get("trait"));
            assertEquals("AXBbCYDE".substring(i, i + 1), row.get("annotation"));
            check(row, p[i], adjusted[i], adjusted[i] < .05);
        }
    }

    @Test void correctedEqualityAtAlphaIsNotSignificant() throws IOException {
        for (String correction : List.of("bh", "bonferroni")) {
            var data = rows(run(P + "F\t2\tT\tA\t.25\nF\t2\tT\tB\t1\n",
                    "enrichment", correction, 0, "--alpha", ".5"), 1);
            check(data.get(0), .25, .5, false);
            check(data.get(1), 1, 1, false);
            assertEquals(.5, value(data.get(0), "alpha"));
        }
    }

    @Test void suppliedZKeepsFiniteLogTailsBelowDoubleRange() throws IOException {
        Path out = run(Z + "Z\t2\tTrait\tA\t40\nZ\t2\tTrait\tB\t0\n", "z", "bonferroni", 0);
        var data = rows(out, 1);
        var extreme = data.get(0);
        assertEquals(40.0, value(extreme, "z"));
        assertEquals(0, value(extreme, "p"));
        assertEquals(0, value(extreme, "adjusted_p"));
        assertEquals(-804.6084420137538, value(extreme, "log_p"), 1e-10);
        assertEquals(-804.6084420137538 + Math.log(2), value(extreme, "log_adjusted_p"), 1e-10);
        assertEquals("true", extreme.get("significant"));
        check(data.get(1), .5, 1, false);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
    }

    @Test void bhRanksUnderflowedEnrichmentValuesByTheirNaturalLogs() throws IOException {
        var data = rows(run(LOG + "F\t3\tT\tA\t0\t-800\n"
                + "F\t3\tT\tB\t0\t-1000\nF\t3\tT\tC\t0\t-900\n", "enrichment", "bh", 0), 1);
        // Corrected rank factors in input order are 1, 3 and 3/2.
        double[] logs = {-800, -1000, -900};
        double[] factors = {1, 3, 1.5};
        assertEquals(3, data.size());
        for (int i = 0; i < logs.length; i++) {
            var row = data.get(i);
            assertEquals(0, value(row, "p"));
            assertEquals(0, value(row, "adjusted_p"));
            assertEquals(logs[i], value(row, "log_p"), 1e-11);
            assertEquals(logs[i] + Math.log(factors[i]), value(row, "log_adjusted_p"), 1e-11);
            assertEquals("true", row.get("significant"));
        }
    }

    @Test void declaredFamiliesMustBeCompleteConsistentAndUnique() throws IOException {
        String valid = "Good\t1\tT\tA\t.02\n";
        String first = "Bad\t2\tT\tB\t.04\n";
        for (String bad : List.of(first, first + first, first + "Bad\t3\tT\tC\t.02\n",
                "Bad\t1\tT\tB\t.04\nBad\t1\tT\tC\t.03\n", "Bad\t0\tT\tB\t.04\n",
                "Bad\t1\tT\t\t.02\n"))
            run(P + valid + bad, "enrichment", "bh", 2);
    }

    @Test void enrichmentRequiresValidProbabilitiesAndEvidenceOfUnderflowForZero() throws IOException {
        for (String p : List.of("0", "-.01", "1.1", "NaN", "Infinity", "NA"))
            run(P + "F\t1\tT\tA\t" + p + "\n", "enrichment", "bh", 2);
        for (String log : List.of("0", "-1", "-100", "NaN", "-Infinity"))
            run(LOG + "F\t1\tT\tA\t0\t" + log + "\n", "enrichment", "bh", 2);
    }

    @Test void positiveEnrichmentRejectsAnInconsistentOrBaseTenLog() throws IOException {
        String input = LOG + "F\t1\tTrait\tA\t0.01\t";
        var data = rows(run(input + Math.log(.01) + "\n", "enrichment", "bh", 0), 1);
        check(data.get(0), .01, .01, true);
        run(input + "-2\n", "enrichment", "bh", 2);
        run(input + (Math.log(.01) + 1e-8) + "\n", "enrichment", "bh", 2);
    }

    @Test void malformedTestsNeverUseAnUnrequestedColumnAsFallback() throws IOException {
        for (String invalid : List.of("1\t0", "1\t-1", "NaN\t1", "1\tInfinity", "1"))
            run(COEF + "F\t1\tT\tA\t" + invalid + "\n", "coefficient", "bh", 2);
        run(Z + "F\t1\tT\tA\tNaN\n", "z", "bh", 2);
        run(P + "F\t1\tT\tA\t.1\n", "z", "bh", 2);
        run(Z + "F\t1\tT\tA\t1\n", "coefficient", "bh", 2);
        run(COEF + "F\t1\tT\tA\t1\t1\n", "enrichment", "bonferroni", 2);
    }

    @Test void invalidTestCorrectionAndAlphaProduceNoTables() throws IOException {
        String input = Z + "F\t1\tT\tA\t2\n";
        run(input, "two-sided", "bh", 2);
        run(input, "z", "none", 2);
        for (String alpha : List.of("0", "-0.01", "1.1", "NaN"))
            run(input, "z", "bh", 2, "--alpha", alpha);
    }

    @Test void missingInputIsASkipWithRecoveryGuidance() throws IOException {
        Path out = run(null, "z", "bh", 3);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Restore"));
    }
}
