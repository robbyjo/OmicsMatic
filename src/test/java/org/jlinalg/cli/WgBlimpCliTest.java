/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;

import static org.junit.jupiter.api.Assertions.*;

class WgBlimpCliTest {
    @TempDir Path dir;
    private static final String METRICS = "sample\taxis\tmethylated\tother\n";
    private static final String GROUPS = "cohort\tgroup\tsample\tvalue\tinclude\n";
    private static final String REGIONS = "contrast\taxis\tstart\tend\tnum_cpgs\tdiff\tqValue\ttool\tmean_cov";
    private static final String DETAILS = "\tmin_site_cov\tcohort_a\trange_a\tcohort_b\trange_b\tt_verified";
    private static final String COVERAGE = "contrast\tsample\taxis\tstart\tend\tcoverage\n";
    private static final String BASE = "c\tx\t10\t21\t5\t-0.2\tNA\tcamel\t5";
    private static final String VALID = "\t5\tCTR\t0.30\tCZ\t0.15\t1";
    private static final String MET = BASE.replace("NA\tcamel", "0.04\tmetilene");
    private static final String BS = BASE.replace("camel", "bsseq");
    private static final String UNKNOWN = BASE.substring(0, BASE.length() - 1) + "NA";

    private String file(String name, String text) throws IOException {
        Path path = dir.resolve(name);
        if (text != null) {
            if (name.endsWith(".gz")) {
                try (var gzip = new GZIPOutputStream(Files.newOutputStream(path))) {
                    gzip.write(text.getBytes(StandardCharsets.UTF_8));
                }
            } else Files.writeString(path, text);
        }
        return path.toString();
    }

    private Path output() { return dir.resolve("review"); }
    private String read(String name) throws IOException {
        return Files.readString(output().resolve(name)).replace("\r\n", "\n");
    }

    private String invoke(int expected, String... args) {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int code = WgBlimpCli.run(args, stream, stream);
            assertEquals(expected, code, log.toString(StandardCharsets.UTF_8));
        }
        return log.toString(StandardCharsets.UTF_8);
    }

    private void run(int code, String operation, String input, String... more) throws IOException {
        var args = new ArrayList<>(List.of(operation, "--input", file("input.tsv", input), "--out", output().toString()));
        args.addAll(List.of(more));
        String log = invoke(code, args.toArray(String[]::new));
        assertTrue(read("analysis-status.json").contains("\"exit_code\":" + code));
        assertFalse(Files.exists(output().resolve("work")));
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.contains(marker), log);
            assertTrue(read("WARNINGS.md").contains(marker));
            for (String name : List.of("combined", "contrasts", "metrics", "groups", "differences"))
                assertFalse(Files.exists(output().resolve(name + ".tsv")), name);
        }
    }

    private void combine(int code, String regions, String... more) throws IOException {
        var options = new ArrayList<>(List.of("--order", file("order.tsv", "axis\ny\nx\n")));
        options.addAll(List.of(more));
        run(code, "combine", regions, options.toArray(String[]::new));
    }

    private List<String> rows(String name) throws IOException {
        return read(name + ".tsv").lines().skip(1).toList();
    }

    private String field(String name, int row, String column) throws IOException {
        List<String> lines = read(name + ".tsv").lines().toList();
        int index = Arrays.asList(lines.get(0).split("\t", -1)).indexOf(column);
        assertTrue(index >= 0, column);
        return lines.get(row).split("\t", -1)[index];
    }

    private double number(String name, int row, String column) throws IOException {
        return Double.parseDouble(field(name, row, column));
    }

    private String[] record(String name, String prefix) throws IOException {
        var results = rows(name).stream().filter(line -> line.startsWith(prefix + "\t")).toList();
        assertEquals(1, results.size(), prefix);
        return results.get(0).split("\t", -1);
    }

    @Test void metricsAverageRowsWithoutPoolingOrRestrictingAll() throws IOException {
        run(0, "metrics", METRICS + "a\tx\t1\t0\na\tx\t0\t99\na\ty\t1\t3\nb\tx\t2\t3\n",
                "--axes", file("axes.tsv", "axis\nx\n"));
        assertEquals(4, rows("metrics").size());
        assertEquals(1.25 / 3, Double.parseDouble(record("metrics", "a\tALL")[2]), 1e-12);
        assertEquals(0.5, Double.parseDouble(record("metrics", "a\tx")[2]), 1e-12);
        assertEquals(0.4, Double.parseDouble(record("metrics", "b\tALL")[2]), 1e-12);
        assertEquals(0.4, Double.parseDouble(record("metrics", "b\tx")[2]), 1e-12);
    }

    @Test void zeroTotalAndAbsentAxisPreserveUndefinedMeans() throws IOException {
        run(0, "metrics", METRICS + "s\tx\t0\t0\ns\ty\t5\t0\n",
                "--axes", file("axes.tsv", "axis\nx\ny\nz\n"));
        for (String axis : List.of("ALL", "x", "z"))
            assertEquals("NaN", record("metrics", "s\t" + axis)[2]);
        assertEquals(1.0, Double.parseDouble(record("metrics", "s\ty")[2]));
        assertTrue(read("analysis-status.json").contains("completed-with-warnings"));
        assertFalse(read("WARNINGS.md").isBlank());
    }

    @Test void gzipMetricsWithoutAxesOnlyReportsOverall() throws IOException {
        invoke(0, "metrics", "--input", file("table.tsv.gz", METRICS + "a.1_b-c\tx\t1\t4\n"),
                "--out", output().toString());
        assertEquals(1, rows("metrics").size());
        assertEquals(0.2, Double.parseDouble(record("metrics", "a.1_b-c\tALL")[2]), 1e-12);
    }

    @ParameterizedTest @ValueSource(strings = {"-1", "0.5", "NaN", "NA"})
    void invalidCounts(String count) throws IOException {
        run(2, "metrics", METRICS + "s\tx\t1\t" + count + "\n");
    }

    @Test void missingAxes() throws IOException {
        run(3, "metrics", METRICS + "s\tx\t1\t1\n", "--axes", file("absent.tsv", null));
    }

    @Test void retainedMeansRangesAndSignedDifference() throws IOException {
        run(0, "groups", GROUPS + "CZ\tg\ts\t0.9\t1\nCTR\tg\ts\t0.1\t1\n"
                + "CTR\tg\tt\t0.5\t1\nCTR\tg\tu\t0.9\t0\nCTR\th\ts\t0.4\t1\n");
        String[] ctr = record("groups", "CTR\tg");
        assertEquals("3", ctr[2]);
        assertEquals("2", ctr[3]);
        assertEquals(0.5, Double.parseDouble(ctr[4]), 1e-12);
        assertEquals(0.8, Double.parseDouble(ctr[5]), 1e-12);
        assertEquals(0.3, Double.parseDouble(ctr[6]), 1e-12);
        assertEquals(0.4, Double.parseDouble(ctr[7]), 1e-12);
        assertEquals(0.0, Double.parseDouble(record("groups", "CZ\tg")[7]));
        assertEquals(-0.6, Double.parseDouble(record("differences", "g")[1]), 1e-12);
        assertEquals("NA", record("differences", "h")[1]);
    }

    @Test void allExcludedDoesNotBecomeZero() throws IOException {
        run(0, "groups", GROUPS + "CTR\tg\ta\t0\t0\nCZ\tg\tb\t1\t1\n");
        String[] ctr = record("groups", "CTR\tg");
        assertEquals("0", ctr[3]);
        assertEquals("NA", ctr[6]);
        assertEquals("NA", ctr[7]);
        assertEquals("NA", record("differences", "g")[1]);
    }

    @Test void duplicateGroupSampleEvenWhenExcluded() throws IOException {
        run(2, "groups", GROUPS + "CTR\tg\ta\t0.4\t1\nCTR\tg\ta\t0.9\t0\n");
    }

    @ParameterizedTest @ValueSource(strings = {
            "C\tg\ts\t0.1\t1", "CTR\tNA\ts\t0.1\t1", "CZ\tg\t-a\t0.1\t0",
            "CZ\tg\ts\t-0.001\t1", "CTR\tg\ts\t1.01\t1", "CTR\tg\ts\tNaN\t0", "CZ\tg\ts\t0.1\t2"})
    void badGroup(String row) throws IOException { run(2, "groups", GROUPS + row + "\n"); }

    @Test void missingInput() throws IOException { run(3, "groups", null); }
    @Test void headerOnly() throws IOException { run(2, "metrics", METRICS); }
    @Test void missingOrderFile() throws IOException {
        run(3, "combine", REGIONS + "\n" + BASE + "\n", "--order", file("absent.tsv", null));
    }
    @Test void duplicateAxis() throws IOException {
        run(2, "combine", REGIONS + "\n" + BASE + "\n", "--order", file("order.tsv", "axis\nx\nx\n"));
    }
    @Test void invalidOption() throws IOException {
        invoke(2, "groups", "--input", file("in.tsv", GROUPS + "CTR\tg\ts\t0\t1\n"),
                "--out", output().toString(), "--unknown", "1");
        assertFalse(Files.exists(output().resolve("groups.tsv")));
    }
    @Test void refusesExistingDirectory() throws IOException {
        Files.createDirectory(output());
        Files.writeString(output().resolve("metrics.tsv"), "original");
        invoke(2, "metrics", "--input", file("in.tsv", METRICS + "s\tx\t1\t1\n"), "--out", output().toString());
        assertEquals("original", read("metrics.tsv"));
    }

    @Test void orderIsStableAcrossContrastsUnknownAxesAndToolTies() throws IOException {
        String first = BASE.replace("c\tx", "z\tx");
        String input = String.join("\n", REGIONS, first, BASE, first.replace("\tx\t", "\ty\t"),
                first.replace("\tx\t", "\tu\t"), first.replace("\tx\t", "\tv\t").replace("10\t21", "1\t1"),
                first.replace("camel", "bsseq"), first.replace("camel", "metilene"),
                first.replace("21\t", "20\t"), first, first.replace("10\t21", "9\t22")) + "\n";
        combine(0, input);
        assertEquals(List.of("3", "10", "8", "6", "1", "9", "7", "5", "4", "2"),
                rows("combined").stream().map(line -> line.split("\t")[0]).toList());
        assertEquals("0", field("combined", 8, "length"));
        assertEquals("1", field("combined", 8, "width"));
    }

    @Test void coverageUsesFirstExactMatchAndIncludesAllSamples() throws IOException {
        String table = COVERAGE + "c\ta\tx\t10\t21\t3\nc\ta\tx\t10\t21\t99\nc\tb\tx\t10\t21\t7\n"
                + "c\ta\tx\t10\t22\t5\nc\tb\tx\t11\t22\t9\nc\tb\ty\t10\t22\t9\nd\tb\tx\t10\t22\t9\n";
        String next = UNKNOWN.replace("21", "22");
        combine(0, String.join("\n", REGIONS, UNKNOWN, next, next.replace("c\tx", "d\tx")) + "\n",
                "--coverage", file("coverage.tsv", table));
        assertEquals(5.0, number("combined", 1, "mean_cov"));
        assertEquals("true", field("combined", 1, "selected"));
        assertEquals("NA", field("combined", 2, "mean_cov"));
        assertEquals("false", field("combined", 2, "selected"));
        assertEquals(9.0, number("combined", 3, "mean_cov"));
        assertEquals("true", field("combined", 3, "selected"));
    }

    @Test void missingFirstValueCannotBeRepairedWithDuplicate() throws IOException {
        combine(0, REGIONS + "\n" + UNKNOWN + "\n", "--coverage", file("coverage.tsv",
                COVERAGE + "c\ta\tx\t10\t21\tNA\nc\ta\tx\t10\t21\t6\nc\tb\tx\t10\t21\t7\n"));
        assertEquals("NA", field("combined", 1, "mean_cov"));
        assertEquals("false", field("combined", 1, "selected"));
    }

    @Test void rosterRequiresUnobservedSamples() throws IOException {
        combine(0, REGIONS + "\n" + UNKNOWN + "\n",
                "--coverage", file("coverage.tsv", COVERAGE + "c\ta\tx\t10\t21\t6\n"),
                "--roster", file("roster.tsv", "contrast\tsample\nc\ta\nc\tb\n"));
        assertEquals("NA", field("combined", 1, "mean_cov"));
        assertEquals("false", field("combined", 1, "selected"));
    }

    @Test void cannotMixReportedAndJoinedCoverage() throws IOException {
        combine(2, REGIONS + "\n" + BASE + "\n", "--coverage",
                file("coverage.tsv", COVERAGE + "c\ta\tx\t10\t21\t7\n"));
    }

    @Test void coverageUnavailable() throws IOException {
        combine(3, REGIONS + "\n" + UNKNOWN + "\n", "--coverage", file("coverage.tsv", null));
    }

    @Test void negativeJoinedCoverage() throws IOException {
        combine(2, REGIONS + "\n" + UNKNOWN + "\n", "--coverage",
                file("coverage.tsv", COVERAGE + "c\ta\tx\t10\t21\t-1\n"));
    }

    @Test void inclusiveSelectionDistinctFromMethods() throws IOException {
        combine(0, String.join("\n", REGIONS + DETAILS, BASE + VALID,
                MET.replace("0.04", "0.05") + VALID, BS + VALID) + "\n",
                "--max-sites", "5", "--min-length", "11", "--max-length", "11", "--max-diff", "0.2");
        assertEquals("out-of-scope", field("combined", 1, "methods"));
        assertEquals("pass", field("combined", 2, "methods"));
        assertEquals("fail", field("combined", 3, "methods"));
        for (int i = 1; i <= 3; i++) assertEquals("true", field("combined", i, "selected"));
    }

    @Test void qIntervalIncludesEndpointsAndMissingValues() throws IOException {
        combine(0, String.join("\n", REGIONS, MET.replace("0.04", "0.039"), MET,
                MET.replace("0.04", "0.05"), MET.replace("0.04", "0.051"),
                MET.replace("0.04", "NA")) + "\n", "--min-q", "0.04", "--max-q", "0.05");
        for (int i : List.of(1, 4)) assertEquals("false", field("combined", i, "selected"));
        for (int i : List.of(2, 3, 5)) assertEquals("true", field("combined", i, "selected"));
    }

    @Test void reportedCoverageAndSiteCoverageAreSeparate() throws IOException {
        combine(0, String.join("\n", REGIONS + DETAILS, BASE + VALID, UNKNOWN + VALID,
                BASE.replace("camel\t5", "camel\t6") + VALID.replace("\t5\t", "\t4\t"))
                + "\n", "--min-cov", "6");
        for (int i : List.of(1, 2)) {
            assertEquals("false", field("combined", i, "selected"));
            assertEquals("pass", field("combined", i, "methods"));
        }
        assertEquals("true", field("combined", 3, "selected"));
        assertEquals("fail", field("combined", 3, "methods"));
    }

    @Test void unknownEvidenceAndKnownFailuresRemainDistinct() throws IOException {
        combine(0, String.join("\n", REGIONS + "\tmin_site_cov", BASE + "\tNA", BASE + "\t4",
                MET.replace("0.04", "NA") + "\t7") + "\n");
        assertEquals("unresolved", field("combined", 1, "methods"));
        assertEquals("fail", field("combined", 2, "methods"));
        assertEquals("unresolved", field("combined", 3, "methods"));
        assertEquals("true", field("combined", 3, "selected"));
        assertFalse(field("combined", 2, "reasons").isBlank());
    }

    @Test void cohortThresholdsFollowLabelsAndTVerificationIsCamelOnly() throws IOException {
        String reversed = "\t5\tCZ\t0.15\tCTR\t0.30\t0";
        combine(0, String.join("\n", REGIONS + DETAILS, BASE + reversed, MET + reversed,
                MET + reversed.replace("0.15", "0.1501"), MET + reversed.replace("0.30", "0.3001"),
                MET + reversed.replace("0.15", "NA")) + "\n");
        assertEquals("fail", field("combined", 1, "methods"));
        assertEquals("pass", field("combined", 2, "methods"));
        assertEquals("fail", field("combined", 3, "methods"));
        assertEquals("fail", field("combined", 4, "methods"));
        assertEquals("unresolved", field("combined", 5, "methods"));
    }

    @Test void browserOptionsDoNotRewriteStudyCriteria() throws IOException {
        combine(0, String.join("\n", REGIONS + DETAILS,
                BASE.replace("\t5\t-0.2", "\t4\t-0.2") + VALID,
                BASE.replace("-0.2", "0.19") + VALID, MET + VALID) + "\n",
                "--tools", "camel", "--min-sites", "4", "--min-diff", "0.19");
        for (int i = 1; i <= 2; i++) {
            assertEquals("true", field("combined", i, "selected"));
            assertEquals("fail", field("combined", i, "methods"));
        }
        assertEquals("false", field("combined", 3, "selected"));
        assertEquals("pass", field("combined", 3, "methods"));
    }

    @Test void prefilterOnlyAffectsBsseqAndSummaryIncludesUnselectedRows() throws IOException {
        String more = BS.replace("-0.2", "0.6").replace("21\t5", "31\t6");
        combine(0, String.join("\n", REGIONS, BS, more, more.replace("0.6", "0.39"),
                BASE, MET.replace("-0.2", "-0.6"), BASE.replace("-0.2", "0.2")) + "\n",
                "--bsseq-min-sites", "6", "--bsseq-min-diff", "0.4", "--tools", "bsseq");
        assertEquals(4, rows("combined").size());
        assertEquals(1, rows("contrasts").size());
        assertEquals("4", field("contrasts", 1, "rows"));
        assertEquals("1", field("contrasts", 1, "selected"));
        assertEquals("2", field("contrasts", 1, "positive"));
        assertEquals("2", field("contrasts", 1, "negative"));
        assertEquals("2", field("contrasts", 1, "camel"));
        assertEquals("1", field("contrasts", 1, "metilene"));
        assertEquals("1", field("contrasts", 1, "bsseq"));
        assertEquals(0, number("contrasts", 1, "mean"), 1e-12);
        assertEquals(0.4, number("contrasts", 1, "mean_abs"), 1e-12);
        assertEquals(0, number("contrasts", 1, "median"), 1e-12);
        assertEquals(0.2, number("contrasts", 1, "variance"), 1e-12);
        assertEquals(-0.6, number("contrasts", 1, "min"));
        assertEquals(0.6, number("contrasts", 1, "max"));
        assertEquals(14.5, number("contrasts", 1, "mean_width"), 1e-12);
        assertEquals(13.5, number("contrasts", 1, "mean_length"), 1e-12);
    }

    @ParameterizedTest @ValueSource(strings = {
            "0\t21\t5\t-0.2\tNA\tcamel\t5", "10\t9\t5\t-0.2\tNA\tcamel\t5",
            "10\t21\t0\t-0.2\tNA\tcamel\t5", "10\t21\t5\t-1.1\tNA\tcamel\t5",
            "10\t21\t5\tNaN\tNA\tcamel\t5", "10\t21\t5\t0.2\t1.1\tmetilene\t5",
            "10\t21\t5\t0.2\t0.1\tbsseq\t5", "10\t21\t5\t0.2\t0.01\tcamel\t5",
            "10\t21\t5\t0.2\tNA\tother\t5", "10\t21\t5\t0.2\tNA\tcamel\t-1"})
    void invalidLateRegionPublishesNoPartialTables(String bad) throws IOException {
        combine(2, REGIONS + "\n" + BASE + "\nc\tx\t" + bad + "\n");
    }

    @Test void unrecognizedVerificationFlag() throws IOException {
        combine(2, REGIONS + DETAILS + "\n" + BASE + VALID.substring(0, VALID.length() - 1) + "2\n");
    }

    @ParameterizedTest @ValueSource(strings = {"--min-sites", "--max-diff", "--min-length", "--min-cov", "--max-q"})
    void nonNumericThresholdCannotPublish(String option) throws IOException {
        invoke(2, "combine", "--input", file("in.tsv", REGIONS + "\n" + BASE + "\n"),
                "--out", output().toString(), "--order", file("axis.tsv", "axis\nx\n"), option, "invalid");
        assertFalse(Files.exists(output().resolve("combined.tsv")));
    }

    @Test void orderCannotBeOmitted() throws IOException {
        invoke(2, "combine", "--input", file("in.tsv", REGIONS + "\n" + BASE + "\n"),
                "--out", output().toString());
        assertFalse(Files.exists(output().resolve("combined.tsv")));
    }
}
