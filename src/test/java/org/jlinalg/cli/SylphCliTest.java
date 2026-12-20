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
import java.util.Locale;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class SylphCliTest {
    private static final String HEADER = "sample_file\tsketch\n";
    private static final String FIRST = "one.fastq.gz\tsketches/one.sylsp\n";
    private static final String SECOND = "two.fastq.gz\tsketches/two.sylsp\n";

    @TempDir Path dir;
    private Path database, samples, sketches, out;

    @BeforeEach void setup() throws IOException {
        // Only the adapter's preflight reads these placeholders. No Sylph installation is required.
        Path input = Files.createDirectory(dir.resolve("input files"));
        sketches = Files.createDirectory(input.resolve("sketches"));
        database = Files.write(dir.resolve("catalog.syldb"), new byte[]{1});
        Files.write(sketches.resolve("one.sylsp"), new byte[]{2});
        Files.write(sketches.resolve("two.sylsp"), new byte[]{3});
        samples = Files.writeString(input.resolve("samples.tsv"), HEADER + FIRST + SECOND);
        out = dir.resolve("result");
    }

    private String run(int expected, String... args) {
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, UTF_8)) {
            int actual = SylphCli.run(args, stream, stream);
            assertEquals(expected, actual, messages.toString(UTF_8));
        }
        String text = messages.toString(UTF_8);
        if (expected != 0) assertTrue(text.contains(expected == 3 ? "SKIP3" : "FAIL2"), text);
        return text;
    }

    private String profile(int expected, String... options) {
        var args = new ArrayList<>(List.of("profile", "--sylph", dir.resolve("absent-sylph").toString(),
                "--database", database.toString(), "--samples", samples.toString(), "--out", out.toString()));
        args.addAll(List.of(options));
        return run(expected, args.toArray(String[]::new));
    }

    private List<String> outputNames() throws IOException {
        try (var paths = Files.list(out)) {
            return paths.map(p -> p.getFileName().toString()).sorted().toList();
        }
    }

    private String diagnostics(int expected) throws IOException {
        assertEquals(List.of("WARNINGS.md", "analysis-status.json", "manifest.yaml"), outputNames());
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains(expected == 3 ? "SKIP3" : "FAIL2"), warnings);
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains(expected == 3 ? "\"skipped\"" : "\"failed\""), status);
        assertFalse(Files.readString(out.resolve("manifest.yaml")).isBlank());
        return warnings.toLowerCase(Locale.ROOT);
    }

    @Test void helpNamesRequiredInputsWithoutStartingAnalysis() {
        String help = run(0, "--help");
        for (String term : List.of("profile", "--sylph", "--database", "--samples", "--out"))
            assertTrue(help.contains(term), help);
        assertFalse(Files.exists(out));
    }

    @Test void validRelativeSketchesReachMissingRuntime() throws IOException {
        profile(3, "--threads", "1", "--timeout", "86400");
        String warnings = diagnostics(3);
        assertTrue(warnings.contains("sylph"), warnings);
        assertEquals(HEADER + FIRST + SECOND, Files.readString(samples));
    }

    @Test void singleUtf8SampleWithAnAbsoluteSketchIsAccepted() throws IOException {
        Files.writeString(samples, HEADER + "étude.fastq.gz\t" + sketches.resolve("one.sylsp") + "\n");
        profile(3);
        diagnostics(3);
    }

    @Test void missingSheetSkips() throws IOException {
        samples = samples.resolveSibling("missing.tsv");
        profile(3);
        String warnings = diagnostics(3);
        assertTrue(warnings.contains("missing.tsv") || warnings.contains("sample"), warnings);
    }

    @Test void missingDatabaseSkips() throws IOException {
        database = database.resolveSibling("missing.syldb");
        profile(3);
        String warnings = diagnostics(3);
        assertTrue(warnings.contains("missing.syldb") || warnings.contains("database"), warnings);
    }

    @Test void missingSecondSketchSkipsEntireAnalysis() throws IOException {
        Files.delete(sketches.resolve("two.sylsp"));
        profile(3);
        String warnings = diagnostics(3);
        assertTrue(warnings.contains("two.sylsp") || warnings.contains("sketch"), warnings);
    }

    @Test void emptySecondSketchIsRejectedBeforeRuntimeLookup() throws IOException {
        Files.write(sketches.resolve("two.sylsp"), new byte[0]);
        profile(2);
        diagnostics(2);
    }

    @Test void emptyDatabaseIsRejectedBeforeRuntimeLookup() throws IOException {
        Files.write(database, new byte[0]);
        profile(2);
        diagnostics(2);
    }

    @Test void wrongDatabaseSuffixFailsEvenWhenFileExists() throws IOException {
        database = Files.write(dir.resolve("catalog.sylsp"), new byte[]{1});
        profile(2);
        diagnostics(2);
    }

    @Test void wrongSketchSuffixFailsEvenWhenFileExists() throws IOException {
        Files.write(sketches.resolve("two.syldb"), new byte[]{3});
        Files.writeString(samples, HEADER + FIRST + "two.fastq.gz\tsketches/two.syldb\n");
        profile(2);
        diagnostics(2);
    }

    @ParameterizedTest
    @ValueSource(strings = {"", HEADER, "sample\tsketch\n" + FIRST, "sketch\tsample_file\n" + FIRST,
            "sample_file\tsketch\textra\n" + FIRST, HEADER + "\tsketches/one.sylsp\n",
            HEADER + "one.fastq.gz\t\n", HEADER + "one.fastq.gz\n", HEADER + FIRST + "x\ty\tz\n"})
    void rejectsMalformedSampleSheets(String content) throws IOException {
        Files.writeString(samples, content);
        profile(2);
        diagnostics(2);
    }

    @Test void malformedUtf8IsRejectedInsteadOfReplacingCharacters() throws IOException {
        byte[] bytes = (HEADER + FIRST).getBytes(UTF_8);
        bytes[HEADER.length()] = (byte) 0xff;
        Files.write(samples, bytes);
        profile(2);
        diagnostics(2);
    }

    @ParameterizedTest
    @ValueSource(strings = {"one.fastq.gz\tsketches/two.sylsp\n", "two.fastq.gz\tsketches/one.sylsp\n",
            "two.fastq.gz\t./sketches/one.sylsp\n"})
    void rejectsRepeatedSampleOrResolvedSketch(String repeated) throws IOException {
        Files.writeString(samples, HEADER + FIRST + repeated);
        profile(2);
        diagnostics(2);
    }

    @ParameterizedTest
    @ValueSource(strings = {"--threads", "--timeout"})
    void rejectsZeroLimits(String option) throws IOException {
        profile(2, option, "0");
        if (Files.exists(out)) diagnostics(2);
    }

    @Test void rejectsUnknownOption() throws IOException {
        profile(2, "--unrecognized", "1");
        if (Files.exists(out)) diagnostics(2);
    }

    @Test void rejectsNonnumericLimit() throws IOException {
        profile(2, "--threads", "one");
        if (Files.exists(out)) diagnostics(2);
    }

    @Test void refusesToOverwriteAnExistingResult() throws IOException {
        Files.createDirectory(out);
        Path prior = Files.writeString(out.resolve("profile.tsv"), "preserve\n");
        profile(2);
        assertEquals(List.of("profile.tsv"), outputNames());
        assertEquals("preserve\n", Files.readString(prior));
    }
}
