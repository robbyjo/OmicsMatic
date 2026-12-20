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
import java.util.UUID;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class MaxLfqCliTest {
    @TempDir Path root;

    private static final String HEAD = "protein\tfeature\trun\tsample\tintensity\tmsms\n";
    private static final String SCALED = HEAD
            + "P\ty\tr2\tB\t40\t1\nP\tx\tr1\tA\t10\t1\n"
            + "P\tx\tr2\tB\t20\t1\nP\ty\tr1\tA\t20\t1\n";
    private static final List<String> OUTPUTS = List.of("profiles.tsv", "edges.tsv",
            "normalization.tsv", "proteins.tsv");

    private record Profile(String protein, String sample, int component, double raw, double lfq) {}

    private List<Profile> profiles(Path dir) throws IOException {
        var result = new ArrayList<Profile>();
        try (var rows = AnalysisFileSupport.open(dir.resolve("profiles.tsv"),
                "protein", "sample", "component", "raw_sum", "lfq")) {
            for (var row : rows) {
                assertTrue(row.isConsistent());
                result.add(new Profile(row.get("protein"), row.get("sample"), Integer.parseInt(row.get("component")),
                        Double.parseDouble(row.get("raw_sum")), Double.parseDouble(row.get("lfq"))));
            }
        }
        return result;
    }

    private Path source(String tsv) throws IOException {
        return Files.writeString(root.resolve(UUID.randomUUID() + ".tsv"), tsv);
    }

    private void invoke(int expected, boolean dispatch, Path input, Path output, String... options) {
        var args = new ArrayList<>(List.of("quantify", "--input", input.toString(), "--out", output.toString()));
        args.addAll(List.of(options));
        if (dispatch) {
            args.add(0, "maxlfq");
            args.addAll(List.of("--no-log", "--no-config"));
        }
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            String[] argv = args.toArray(String[]::new);
            int actual = dispatch ? JLinAlgCli.run(argv, stream, stream) : MaxLfqCli.run(argv, stream, stream);
            assertEquals(expected, actual, log::toString);
        }
        if (expected != 0) assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"), log::toString);
    }

    private Path check(int code, String tsv, String... options) throws IOException {
        Path out = root.resolve(UUID.randomUUID().toString());
        invoke(code, false, tsv == null ? root.resolve("absent.tsv") : source(tsv), out, options);
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0)
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code == 3 ? "SKIP3" : "FAIL2"));
        for (String name : OUTPUTS) assertEquals(code == 0, Files.isRegularFile(out.resolve(name)), name);
        return out;
    }

    @Test void defaultDelayedNormalizationRemovesCommonScaleButPreservesRawTotal() throws IOException {
        var rows = profiles(check(0, SCALED));
        assertEquals(2, rows.size());
        assertEquals(List.of("A", "B"), rows.stream().map(Profile::sample).toList());
        assertEquals(30, rows.get(0).raw(), 1e-10);
        assertEquals(60, rows.get(1).raw(), 1e-10);
        for (Profile p : rows) {
            assertEquals("P", p.protein());
            assertTrue(p.component() > 0);
            assertEquals(45, p.lfq(), 1e-8);
        }
    }

    @Test void dispatchWithoutNormalizationPreservesTwofoldRatio() throws IOException {
        Path out = root.resolve("dispatched");
        invoke(0, true, source(SCALED), out, "--normalization", "none");
        var rows = profiles(out);
        assertEquals(2, rows.size());
        assertEquals(30, rows.get(0).lfq(), 1e-9);
        assertEquals(60, rows.get(1).lfq(), 1e-9);
        assertEquals(2, Files.readAllLines(out.resolve("edges.tsv")).size());
    }

    @Test void zeroIsAbsentAndMinimumCanBeChanged() throws IOException {
        String tsv = SCALED.replace("B\t40\t1", "B\t0\t0");
        Path out = check(0, tsv, "--normalization", "none");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
        assertEquals(1, Files.readAllLines(out.resolve("edges.tsv")).size());
        var rows = profiles(out);
        assertEquals(2, rows.size());
        for (Profile row : rows) {
            assertEquals(0, row.component());
            assertEquals(0, row.lfq(), 0);
        }
        var relaxed = profiles(check(0, tsv, "--normalization", "none", "--min-ratios", "1"));
        assertEquals(50.0 / 3, relaxed.get(0).lfq(), 1e-9);
        assertEquals(100.0 / 3, relaxed.get(1).lfq(), 1e-9);
    }

    @Test void directIdentificationOnEitherSideIsEnoughPerSharedFeature() throws IOException {
        String tsv = SCALED.replace("B\t40\t1", "B\t40\t0").replace("A\t10\t1", "A\t10\t0");
        var kept = profiles(check(0, tsv, "--normalization", "none", "--msms", "required"));
        assertEquals(30, kept.get(0).lfq(), 1e-9);
        String matched = tsv.replace("B\t20\t1", "B\t20\t0");
        var filtered = profiles(check(0, matched, "--normalization", "none", "--msms", "required"));
        assertEquals(0, filtered.get(0).component());
        assertEquals(0, filtered.get(1).lfq(), 0);
        assertEquals(60, profiles(check(0, matched, "--normalization", "none")).get(1).lfq(), 1e-9);
    }

    @Test void duplicatePolicySumsTechnicalEntriesOnlyWhenRequested() throws IOException {
        String entries = SCALED.replace("A\t10\t1", "A\t4\t1") + "P\tx\tr1\tA\t6\t1\n";
        check(2, entries, "--normalization", "none");
        var rows = profiles(check(0, entries, "--duplicates", "sum", "--normalization", "none"));
        assertEquals(30, rows.get(0).raw(), 0);
        assertEquals(30, rows.get(0).lfq(), 1e-9);
        assertEquals(60, rows.get(1).lfq(), 1e-9);
    }

    @Test void technicalFractionsSumBeforeComparisonAndDoNotCreateSamples() throws IOException {
        String tsv = SCALED.replace("A\t10\t1", "A\t4\t1") + "P\tx\tr3\tA\t6\t1\n";
        var rows = profiles(check(0, tsv, "--normalization", "none"));
        assertEquals(2, rows.size());
        assertEquals(30, rows.get(0).lfq(), 1e-9);
        assertEquals(60, rows.get(1).lfq(), 1e-9);
    }

    @Test void stabilizationUsesTotalRatioAtFivefoldCoverageImbalance() throws IOException {
        StringBuilder tsv = new StringBuilder(SCALED);
        for (int i = 0; i < 8; i++) tsv.append("P\tz").append(i).append("\tr1\tA\t15\t1\n");
        var plain = profiles(check(0, tsv.toString(), "--normalization", "none"));
        var stabilized = profiles(check(0, tsv.toString(), "--normalization", "none", "--stabilize", "yes"));
        assertEquals(70, plain.get(0).lfq(), 1e-9);
        assertEquals(140, plain.get(1).lfq(), 1e-9);
        assertEquals(150, stabilized.get(0).lfq(), 1e-9);
        assertEquals(60, stabilized.get(1).lfq(), 1e-9);
    }

    @Test void sortByProteinThenSampleIndependentOfRowOrder() throws IOException {
        String first = SCALED.replace("P\t", "Q\t").replace("\tx\t", "\tz\t").replace("\ty\t", "\tw\t");
        var rows = profiles(check(0, first + SCALED.substring(HEAD.length()), "--normalization", "none"));
        assertEquals(List.of("P/A", "P/B", "Q/A", "Q/B"),
                rows.stream().map(r -> r.protein() + "/" + r.sample()).toList());
    }

    @Test void inconsistentRunMapNeverPublishesPartialTables() throws IOException {
        check(2, SCALED + "P\tz\tr1\tB\t10\t1\n", "--normalization", "none");
    }

    @Test void rejectInvalidNumbersHeadersAndMalformedRows() throws IOException {
        for (String v : List.of("-1", "Infinity", "NaN", "nonsense"))
            check(2, SCALED.replace("A\t10\t1", "A\t" + v + "\t1"));
        check(2, SCALED.replace("intensity", "other"));
        check(2, SCALED + "P\tz\tr2\tB\n");
        check(2, SCALED.replace("A\t10\t1", "A\t10\t3"));
    }

    @Test void invalidOptionsFailWithoutAnyPublishedResults() throws IOException {
        Path input = source(SCALED);
        for (String option : List.of("--normalization", "--stabilize", "--msms", "--duplicates", "--min-ratios")) {
            Path out = root.resolve(UUID.randomUUID().toString());
            invoke(2, false, input, out, option, option.equals("--min-ratios") ? "0" : "invalid");
            for (String name : OUTPUTS) assertFalse(Files.exists(out.resolve(name)));
        }
    }

    @Test void missingInputGivesActionableSkip() throws IOException {
        check(3, null);
    }

    @Test void neverOverwriteAnExistingAnalysis() throws IOException {
        Path out = check(0, SCALED);
        byte[] original = Files.readAllBytes(out.resolve("profiles.tsv"));
        invoke(2, false, source(SCALED), out, "--normalization", "none");
        assertArrayEquals(original, Files.readAllBytes(out.resolve("profiles.tsv")));
    }
}
