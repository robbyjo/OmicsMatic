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
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.junit.jupiter.params.provider.ValueSource;

class Deseq2RefitCliTest {
    private static final String MIN = "--min-replicates-for-replace";
    private static final String ESTIMATE = "--estimate-dispersions";
    private static final List<String> REPORTS = List.of("results.tsv", "selected.tsv", "audit.tsv",
            "size-factors.tsv", "dispersions.tsv", "mu.tsv", "hat.tsv", "cooks.tsv", "diagnostics.tsv");
    @TempDir Path dir;
    private Path counts, design, factors, dispersions;

    @BeforeEach void inputs() throws IOException {
        // Seven replicates per design cell, with one influential count in the first cell.
        var header = new StringBuilder("gene");
        var model = new StringBuilder("sample\tIntercept\tcondition\n");
        var offsets = new StringBuilder("sample\tsizeFactor\n");
        for (int i = 1; i <= 14; i++) {
            header.append("\ts").append(i);
            model.append("s").append(i).append("\t1\t").append(i <= 7 ? 0 : 1).append('\n');
            offsets.append("s").append(i).append("\t1\n");
        }
        counts = Files.writeString(dir.resolve("counts.tsv"), header + "\n"
                + "spike\t290" + "\t10".repeat(13) + "\n"
                + "stable" + "\t20".repeat(14) + "\n"
                + "zero" + "\t0".repeat(14) + "\n");
        design = Files.writeString(dir.resolve("design.tsv"), model);
        factors = Files.writeString(dir.resolve("size factors.tsv"), offsets);
        dispersions = Files.writeString(dir.resolve("fixed.tsv"),
                "gene\tdispersion\nspike\t0.12\nstable\t0.10\nzero\tNA\n");
    }

    private String invoke(int expected, String... options) {
        var args = new ArrayList<>(List.of("deseq2-tools", "fit", "--no-config", "--no-log"));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        String text = log.toString(UTF_8);
        if (expected != 0) assertTrue(text.contains(expected == 3 ? "SKIP3" : "FAIL2"), text);
        return text;
    }

    private String fit(int expected, Path out, String... options) {
        boolean existing = Files.exists(out);
        var args = new ArrayList<>(List.of("--counts", counts.toString(), "--design", design.toString(),
                "--size-factors", factors.toString(), "--coefficient", "condition", "--filtering", "false",
                "--out", out.toString()));
        args.addAll(List.of(options));
        String log = invoke(expected, args.toArray(String[]::new));
        if (!existing && expected != 0) {
            for (String name : REPORTS) assertFalse(Files.exists(out.resolve(name)), name);
        }
        return log;
    }

    @Test void omittedAndOffRetainTheSameUnreplacedCountsAndCooksExclusions() throws IOException {
        Path original = dir.resolve("default"), off = dir.resolve("explicit off");
        fit(0, original, "--dispersions", dispersions.toString());
        fit(0, off, "--dispersions", dispersions.toString(), MIN, "off");
        for (String name : REPORTS)
            assertArrayEquals(Files.readAllBytes(original.resolve(name)), Files.readAllBytes(off.resolve(name)), name);
        for (String name : List.of("WARNINGS.md", "analysis-status.json"))
            assertEquals(Files.readString(original.resolve(name)), Files.readString(off.resolve(name)), name);
        String[] spike = Files.readAllLines(original.resolve("results.tsv")).get(1).split("\t");
        assertEquals("spike", spike[0]);
        assertEquals(30.0, Double.parseDouble(spike[1]), 1e-12);
        assertEquals("NA", spike[5]);
        assertEquals("NA", spike[6]);
        assertTrue(Files.readString(original.resolve("audit.tsv")).contains("spike\tcooks\t"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"-1", "0", "2", "3.5", "true", "2147483648"})
    void invalidThresholdFailsBeforeRuntimeLookup(String value) {
        fit(2, dir.resolve("invalid"), ESTIMATE, "mean", MIN, value);
    }

    @Test void replacementRequiresExactlyOneSupportedEstimationMode() {
        fit(2, dir.resolve("fixed"), "--dispersions", dispersions.toString(), MIN, "7");
        fit(2, dir.resolve("both"), "--dispersions", dispersions.toString(), ESTIMATE, "mean", MIN, "3");
        fit(2, dir.resolve("neither"), MIN, "3");
        fit(2, dir.resolve("unsupported"), ESTIMATE, "unknown", MIN, "3");
    }

    @ParameterizedTest
    @CsvSource({"parametric,3", "local,7", "mean,8", "mean,off"})
    void estimatingStillRequiresRWithoutEnoughReplicatesOrWithReplacementOff(String mode, String minimum)
            throws IOException {
        Path out = dir.resolve("missing runtime");
        String log = fit(3, out, ESTIMATE, mode, MIN, minimum);
        for (String message : List.of(log, Files.readString(out.resolve("WARNINGS.md")))) {
            assertTrue(message.contains("SKIP3"), message);
            assertTrue(message.contains("--rscript"), message);
            assertTrue(message.contains("DESeq2"), message);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
    }

    @Test void existingResultsSurviveAReplacementRequest() throws IOException {
        Path out = dir.resolve("published");
        fit(0, out, "--dispersions", dispersions.toString());
        byte[] results = Files.readAllBytes(out.resolve("results.tsv"));
        String status = Files.readString(out.resolve("analysis-status.json"));
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        fit(2, out, ESTIMATE, "mean", MIN, "7");
        assertArrayEquals(results, Files.readAllBytes(out.resolve("results.tsv")));
        assertEquals(status, Files.readString(out.resolve("analysis-status.json")));
        assertEquals(warnings, Files.readString(out.resolve("WARNINGS.md")));
    }

    @Test void helpListsReplacementAndRuntimeOptions() {
        String help = invoke(0, "--help");
        for (String option : List.of(MIN, ESTIMATE, "--rscript"))
            assertTrue(help.contains(option), help);
        assertTrue(help.matches("(?s).*\\boff\\b.*"), help);
    }
}
