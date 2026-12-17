/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class LdscBatchTest {
    private static final int ROWS = 128;
    private static final String TRAITS = "trait\tfile\nalpha\ta.tsv\nbeta\tb.tsv\n";
    private static final String PLAN = "trait1\ttrait2\th2_intercept1\th2_intercept2\tgcov_intercept\ttwo_step\n";
    private static final String FIXED = "alpha\tbeta\t1\t1\t0\toff\n";
    @TempDir Path dir;

    private record Result(int code, String console) { }

    private static Result invoke(String... args) {
        var bytes = new ByteArrayOutputStream();
        try (var output = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            int code = LdscToolsCli.run(args, output, output);
            return new Result(code, bytes.toString(StandardCharsets.UTF_8));
        }
    }

    // Keep the relative trait files outside the process working directory.
    private void inputs(String traits) throws IOException {
        Path data = Files.createDirectory(dir.resolve("study"));
        Files.writeString(data.resolve("traits.tsv"), traits);
        var reference = new StringBuilder("CHR\tSNP\tBP\tL2\tW_L2\n");
        var a = new StringBuilder("SNP\tA1\tA2\tZ\tN\n");
        var b = new StringBuilder(a);
        for (int i = 0; i < ROWS; i++) {
            String id = "rs" + (i + 1);
            double ld = 1 + i / 10.0;
            int sign = i % 2 == 0 ? 1 : -1;
            double za = sign * Math.sqrt(1.2 + .32 * ld + .03 * (i % 7));
            double zb = sign * (i % 5 < 2 ? -1 : 1) * Math.sqrt(1.15 + .25 * ld + .025 * (i % 9));
            reference.append("1\t").append(id).append('\t').append(i + 100).append('\t')
                    .append(ld).append('\t').append(1 + ld / 2).append('\n');
            a.append(id).append("\tA\tC\t").append(za).append("\t10000\n");
            b.append(id).append("\tA\tC\t").append(zb).append("\t12000\n");
        }
        Files.writeString(dir.resolve("reference.tsv"), reference);
        Files.writeString(data.resolve("a.tsv"), a);
        Files.writeString(data.resolve("b.tsv"), b);
    }

    private Result run(String pairs, String... options) {
        var args = new ArrayList<>(List.of("rg-batch", "--traits", dir.resolve("study/traits.tsv").toString(),
                "--reference", dir.resolve("reference.tsv").toString(), "--m", "1000", "--n-blocks", "4",
                "--pairs", pairs, "--out", dir.resolve("results").toString()));
        args.addAll(List.of(options));
        return invoke(args.toArray(String[]::new));
    }

    private String plan(String text) throws IOException {
        return Files.writeString(dir.resolve("plan.tsv"), text).toString();
    }

    private List<String> results(String name) throws IOException {
        return Files.readAllLines(dir.resolve("results").resolve(name));
    }

    private void checkPairs(String... expected) throws IOException {
        var lines = results("pairs.tsv");
        assertTrue((lines.get(0) + "\t").startsWith("trait1\ttrait2\tstatus\t"));
        assertEquals(expected.length + 1, lines.size());
        assertEquals(Set.of(expected), lines.stream().skip(1).map(line -> {
            var fields = line.split("\t", -1);
            return String.join("\t", fields[0], fields[1], fields[2]);
        }).collect(Collectors.toSet()));
    }

    private void checkOneAdmitted() throws IOException {
        var table = results("correlations.tsv");
        assertEquals(2, table.size());
        var row = List.of(table.get(1).split("\t", -1));
        assertTrue(row.contains("alpha") && row.contains("beta"), table::toString);
        assertFalse(row.contains("NaN") || row.contains("Infinity") || row.contains("-Infinity"));
        assertTrue(Files.isRegularFile(dir.resolve("results/analysis-status.json")));
    }

    @Test void helpDescribesBatchOptionsWithoutReadingFiles() {
        var result = invoke("rg-batch", "--help");
        assertEquals(0, result.code, result.console);
        for (String option : List.of("rg-batch", "--traits", "--pairs", "--reference"))
            assertTrue(result.console.contains(option), result.console);
    }

    @Test void allPairsUsesRelativePathsAndEmitsCompressedVariantAudit() throws IOException {
        inputs(TRAITS);
        var result = run("all", "--model", "fixed", "--audit-variants", "yes");
        assertEquals(0, result.code, result.console);
        checkPairs("alpha\tbeta\tOK");
        checkOneAdmitted();
        try (var in = new GZIPInputStream(Files.newInputStream(dir.resolve("results/variants-1.tsv.gz")))) {
            var rows = new String(in.readAllBytes(), StandardCharsets.UTF_8).lines().toList();
            assertEquals(ROWS + 1, rows.size());
            assertTrue(List.of(rows.get(1).split("\t")).contains("rs1"));
            assertTrue(List.of(rows.get(ROWS).split("\t")).contains("rs128"));
        }
    }

    @Test void explicitPairPlanSelectsOnlyRequestedTraits() throws IOException {
        inputs(TRAITS + "gamma\tc.tsv\n");
        Files.copy(dir.resolve("study/b.tsv"), dir.resolve("study/c.tsv"));
        var result = run(plan(PLAN + FIXED));
        assertEquals(0, result.code, result.console);
        checkPairs("alpha\tbeta\tOK");
        checkOneAdmitted();
    }

    @Test void missingTraitSkipsOnlyItsPairs() throws IOException {
        inputs(TRAITS + "gamma\tmissing.tsv\n");
        var result = run("all", "--model", "fixed");
        assertEquals(3, result.code, result.console);
        checkPairs("alpha\tbeta\tOK", "alpha\tgamma\tSKIP3", "beta\tgamma\tSKIP3");
        checkOneAdmitted();
        String warnings = Files.readString(dir.resolve("results/WARNINGS.md"));
        assertTrue(warnings.contains("SKIP3") && warnings.contains("gamma"), warnings);
    }

    @Test void tooFewSharedRowsFailOnlyAffectedPairs() throws IOException {
        inputs(TRAITS + "gamma\tshort.tsv\n");
        Files.writeString(dir.resolve("study/short.tsv"), "SNP\tA1\tA2\tZ\tN\nrs1\tA\tC\t1.3\t5000\n");
        var result = run("all", "--model", "fixed");
        assertEquals(2, result.code, result.console);
        checkPairs("alpha\tbeta\tOK", "alpha\tgamma\tFAIL2", "beta\tgamma\tFAIL2");
        checkOneAdmitted();
        assertTrue(Files.readString(dir.resolve("results/WARNINGS.md")).contains("FAIL2"));
    }

    @Test void nonpositiveHeritabilityCannotProduceAnAdmittedCorrelation() throws IOException {
        inputs(TRAITS);
        var weak = new StringBuilder("SNP\tA1\tA2\tZ\tN\n");
        for (int i = 1; i <= ROWS; i++)
            weak.append("rs").append(i).append("\tA\tC\t").append(.1 + .01 * (i % 10)).append("\t10000\n");
        Files.writeString(dir.resolve("study/a.tsv"), weak);
        var result = run("all", "--model", "fixed");
        assertEquals(2, result.code, result.console);
        checkPairs("alpha\tbeta\tFAIL2");
        Path table = dir.resolve("results/correlations.tsv");
        if (Files.exists(table)) assertEquals(1, Files.readAllLines(table).size());
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "trait1\ttrait2\nalpha\tbeta\n",
            PLAN + FIXED + FIXED,
            PLAN + FIXED + "beta\talpha\tfree\tfree\tfree\toff\n",
            PLAN + "alpha\talpha\t1\t1\t0\toff\n",
            PLAN + "alpha\tunknown\t1\t1\t0\toff\n",
            PLAN + "alpha\tbeta\tfree\t1\tfree\t30\n",
            PLAN + "alpha\tbeta\tfree\tfree\tfree\t0\n",
            PLAN + "alpha\tbeta\tfree\tfree\tNaN\toff\n"
    })
    void malformedPlanIsRejectedBeforeFitting(String text) throws IOException {
        inputs(TRAITS);
        var result = run(plan(text));
        assertEquals(2, result.code, result.console);
        assertFalse(Files.exists(dir.resolve("results/correlations.tsv")));
    }

    @Test void globalModelCannotOverrideExplicitPlan() throws IOException {
        inputs(TRAITS);
        var result = run(plan(PLAN + FIXED), "--model", "free");
        assertEquals(2, result.code, result.console);
    }

    @Test void existingOutputIsUntouched() throws IOException {
        inputs(TRAITS);
        Path output = Files.createDirectory(dir.resolve("results"));
        Path sentinel = Files.writeString(output.resolve("pairs.tsv"), "keep me");
        var result = run("all", "--model", "fixed");
        assertEquals(2, result.code, result.console);
        assertEquals("keep me", Files.readString(sentinel));
        try (var entries = Files.list(output)) {
            assertEquals(List.of(sentinel), entries.toList());
        }
    }
}
