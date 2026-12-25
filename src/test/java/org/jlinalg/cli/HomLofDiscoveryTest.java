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
import org.apache.commons.csv.CSVRecord;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class HomLofDiscoveryTest {
    @TempDir Path tmp;
    private int runs;

    private static final String ROSTER = "a1\tA\na2\tA\nb1\tB\nb2\tB\nc1\tC\n";
    private static final String PAIRS = "a1\tM\na2\tM\nb1\tX\nb1\tY\nb2\tX\n";

    private Path run(int code, String profile, String data, String... options) throws IOException {
        int id = ++runs;
        Path input = tmp.resolve("input" + id + ".tsv");
        if (data != null) Files.writeString(input, data);
        Path out = tmp.resolve("out" + id);
        var args = new ArrayList<>(List.of("homlof-discovery", "--profile", profile,
                "--input", input.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        var messages = new ByteArrayOutputStream();
        try (var log = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            assertEquals(code, StudyStatsCli.run(args.toArray(String[]::new), log, log),
                    () -> messages.toString(StandardCharsets.UTF_8));
        }
        if (code != 0) {
            assertFalse(Files.exists(out.resolve("curve.tsv")));
            assertFalse(Files.exists(out.resolve("comparisons.tsv")));
            assertFalse(Files.exists(out.resolve("work")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
        }
        return out;
    }

    private Path participants(int code, String roster, String pairs, String... extra) throws IOException {
        var pairsFile = Files.writeString(tmp.resolve("pairs" + runs + ".tsv"), "sample\tgene\n" + pairs);
        var options = new ArrayList<>(List.of("--carriers", pairsFile.toString(),
                "--step", "1", "--replicates", "200", "--seed", "1"));
        options.addAll(List.of(extra));
        return run(code, "participants", "sample\tgroup\n" + roster, options.toArray(String[]::new));
    }

    private static List<CSVRecord> table(Path out, String name) throws IOException {
        try (var input = AnalysisFileSupport.open(out.resolve(name))) {
            return input.getRecords();
        }
    }

    private static CSVRecord point(Path out, int n, int k) throws IOException {
        var matches = table(out, "curve.tsv").stream().filter(row ->
                Integer.parseInt(row.get("sample_size")) == n && Integer.parseInt(row.get("threshold")) == k).toList();
        assertEquals(1, matches.size(), "Expected one row for n=" + n + " and k=" + k);
        return matches.get(0);
    }

    private static CSVRecord comparison(Path out, String name) throws IOException {
        return table(out, "comparisons.tsv").stream()
                .filter(row -> row.get("population").equals(name)).findFirst().orElseThrow();
    }

    private static double value(CSVRecord row, String key) { return Double.parseDouble(row.get(key)); }

    @Test void exactExpectationsOverTenUnorderedPairsUseTheWholeRoster() throws IOException {
        var out = run(0, "counts", "gene\tcarriers\nzero\t0\none\t1\ntwo\t2\nall\t5\n",
                "--population", "5", "--step", "2");
        // The two-carrier gene occurs in seven of ten pairs and has both carriers in one pair.
        assertEquals(2.1, value(point(out, 2, 1), "expected"), 1e-12);
        assertEquals(1.1, value(point(out, 2, 2), "expected"), 1e-12);
        assertEquals(0, value(point(out, 2, 10), "expected"));
        assertEquals(0, value(point(out, 0, 1), "expected"));
        assertEquals(3, value(point(out, 5, 1), "expected"));
        assertEquals(2, value(point(out, 5, 2), "expected"));
        assertEquals(12, table(out, "curve.tsv").size());
        for (var row : table(out, "curve.tsv")) {
            assertEquals("NA", row.get("mean"));
            assertEquals("NA", row.get("sd"));
            assertEquals("0", row.get("replicates"));
        }
    }

    @Test void tenthCarrierThresholdIsInclusive() throws IOException {
        var out = run(0, "counts", "gene\tcarriers\nx\t10\ny\t12\n", "--population", "12", "--step", "1");
        assertEquals(0, value(point(out, 9, 10), "expected"));
        assertEquals(1.0 + 1.0 / 66, value(point(out, 10, 10), "expected"), 1e-12);
        assertEquals(1.0 + 2.0 / 12, value(point(out, 11, 10), "expected"), 1e-12);
        assertEquals(2, value(point(out, 12, 10), "expected"));
    }

    @Test void fullDrawHasNoVarianceAndCountsDistinctGenes() throws IOException {
        Path out = participants(0, ROSTER, PAIRS);
        for (int threshold : List.of(1, 2, 10)) {
            int expected = threshold == 1 ? 3 : threshold == 2 ? 2 : 0;
            var full = point(out, 5, threshold);
            assertEquals(expected, value(full, "expected"));
            assertEquals(expected, value(full, "mean"));
            assertEquals(0, value(full, "sd"));
            assertEquals(0, value(point(out, 0, threshold), "mean"));
            assertEquals(0, value(point(out, 0, threshold), "sd"));
        }
        assertEquals("200", point(out, 2, 1).get("replicates"));
    }

    @Test void participantOverlapChangesVarianceDespiteIdenticalMarginalCounts() throws IOException {
        String roster = "a\tG\nb\tG\nc\tH\nd\tH\n";
        var together = point(participants(0, roster, "a\tX\na\tY\nb\tX\nb\tY\n"), 1, 1);
        var apart = point(participants(0, roster, "a\tX\nb\tX\nc\tY\nd\tY\n"), 1, 1);
        assertEquals(1, value(together, "expected"), 1e-12);
        assertEquals(1, value(apart, "expected"), 1e-12);
        assertEquals(1, value(apart, "mean"));
        assertEquals(0, value(apart, "sd"));
        assertTrue(value(together, "sd") > 0.9);
    }

    @Test void groupComparisonExcludesEveryMemberOfThatGroupAndKeepsNoncarriers() throws IOException {
        var out = participants(0, ROSTER, PAIRS, "--compare-groups", "true", "--match-replicates", "250");
        var row = comparison(out, "A");
        assertEquals("OK", row.get("status"));
        assertEquals("3", row.get("available"));
        assertEquals("2", row.get("participants"));
        assertEquals("1", row.get("observed"));
        // b1, b2 and noncarrier c1 give 2, 2 and 1 discoveries in the three possible pairs.
        assertEquals(5.0 / 3, value(row, "expected"), 1e-12);
        assertEquals("250", row.get("replicates"));
        assertTrue(value(row, "mean") >= 1 && value(row, "mean") <= 2);
        assertTrue(value(row, "sd") > 0);
    }

    @Test void identicalSeedReplaysDiscoveryAndIndependentGroupMatching() throws IOException {
        String[] options = {"--compare-groups", "true", "--match-replicates", "250"};
        Path a = participants(0, ROSTER, PAIRS, options);
        Path b = participants(0, ROSTER, PAIRS, options);
        for (String file : List.of("curve.tsv", "comparisons.tsv"))
            assertEquals(-1, Files.mismatch(a.resolve(file), b.resolve(file)));
    }

    @Test void oversizedComparisonIsReportedWithoutReplacementOrExtrapolation() throws IOException {
        Path targets = Files.writeString(tmp.resolve("targets.tsv"),
                "population\tparticipants\tobserved\nsmall\t2\t1\nlarge\t6\t2\n");
        Path out = run(0, "counts", "gene\tcarriers\nx\t2\n", "--population", "5",
                "--step", "1", "--targets", targets.toString());
        var small = comparison(out, "small");
        assertEquals(0.7, value(small, "expected"), 1e-12);
        assertEquals("NA", small.get("sd"));
        var large = comparison(out, "large");
        assertEquals("TOO_LARGE", large.get("status"));
        assertEquals("NA", large.get("expected"));
        assertEquals("NA", large.get("mean"));
        assertEquals("NA", large.get("sd"));
    }

    @Test void invalidOrDuplicateMarginalsFailWithoutPartialTables() throws IOException {
        for (String rows : List.of("x\t1\nx\t2\n", "x\t-1\n", "x\t6\n", "x\t2.5\n"))
            run(2, "counts", "gene\tcarriers\n" + rows, "--population", "5", "--step", "1");
    }

    @Test void mismatchedParticipantsAndDuplicatePairsAreRejected() throws IOException {
        participants(2, ROSTER + "a1\tD\n", PAIRS);
        participants(2, ROSTER, PAIRS + "missing\tX\n");
        participants(2, ROSTER, PAIRS + "b1\tX\n");
    }

    @Test void absentInputsSkipWithoutPublishingPartialCurves() throws IOException {
        run(3, "counts", null, "--population", "5", "--step", "1");
        run(3, "participants", "sample\tgroup\n" + ROSTER, "--carriers", tmp.resolve("absent.tsv").toString());
    }
}
