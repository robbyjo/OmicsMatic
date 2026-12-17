/* SPDX-License-Identifier: GPL-3.0-or-later */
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
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.yaml.snakeyaml.Yaml;

class LongReadQcCliTest {
    private static final String RECORD = "@read1 first\nACGTN\n+\nIIIII\n";
    @TempDir Path root;

    private Path input() { return root.resolve("synthetic reads.fastq"); }
    private Path output() { return root.resolve("quality result"); }

    private String[] missingRuntime(String mode) {
        if (mode.equals("porechop"))
            return new String[]{"--executable", root.resolve("absent porechop").toString()};
        return new String[]{"--script", root.resolve("absent script.sh").toString(),
                "--blastn", root.resolve("absent blastn").toString()};
    }

    private String invoke(String mode, Path file, int code, String... options) {
        var args = new ArrayList<>(List.of(mode, "--input", file.toString(), "--out", output().toString()));
        args.addAll(List.of(options));
        var errors = new ByteArrayOutputStream();
        try (var out = new PrintStream(new ByteArrayOutputStream());
             var err = new PrintStream(errors, true, StandardCharsets.UTF_8)) {
            assertEquals(code, LongReadQcCli.run(args.toArray(String[]::new), out, err),
                    () -> errors.toString(StandardCharsets.UTF_8));
        }
        return errors.toString(StandardCharsets.UTF_8);
    }

    private void checkStopped(String mode, Path file, int code, String... options) throws IOException {
        byte[] before = Files.exists(file) ? Files.readAllBytes(file) : null;
        String marker = code == 3 ? "SKIP3" : "FAIL2";
        String errors = invoke(mode, file, code, options);
        assertTrue(errors.contains(marker), errors);
        if (before == null) assertFalse(Files.exists(file));
        else assertArrayEquals(before, Files.readAllBytes(file));

        Map<?, ?> status = new Yaml().load(Files.readString(output().resolve("analysis-status.json")));
        assertEquals(code == 3 ? "skipped" : "failed", status.get("status"));
        assertEquals(code, status.get("exit_code"));
        assertTrue(Files.isRegularFile(output().resolve("manifest.yaml")));
        String warnings = Files.readString(output().resolve("WARNINGS.md"));
        assertTrue(warnings.contains(marker), warnings);
        for (String name : List.of("summary.tsv", "decisions.tsv", "reads.fastq.gz", "pending"))
            assertFalse(Files.exists(output().resolve(name)), name);
    }

    @Test void topLevelHelpListsBothModesAndPrerequisites() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"longread-qc", "--help"}, stream, stream));
        }
        String text = log.toString(StandardCharsets.UTF_8);
        for (String word : List.of("porechop", "hifi", "--input", "--out", "--executable",
                "--script", "--blastn", "SKIP3", "FAIL2"))
            assertTrue(text.contains(word), word + " missing from " + text);
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void missingInputSkips(String mode) throws IOException {
        checkStopped(mode, input(), 3, missingRuntime(mode));
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void omittedRuntimeSkipsAfterCheckingInput(String mode) throws IOException {
        checkStopped(mode, Files.writeString(input(), RECORD), 3);
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void missingRuntimeSkipsForValidCompressedInput(String mode) throws IOException {
        Path compressed = root.resolve("synthetic reads.fastq.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(compressed))) {
            gzip.write(RECORD.getBytes(StandardCharsets.UTF_8));
        }
        checkStopped(mode, compressed, 3, missingRuntime(mode));
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void emptyFileFailsBeforeRuntimeLookup(String mode) throws IOException {
        checkStopped(mode, Files.createFile(input()), 2, missingRuntime(mode));
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void truncatedFinalRecordFailsBeforeRuntimeLookup(String mode) throws IOException {
        Files.writeString(input(), RECORD + "@read2\nACGT\n+\n");
        checkStopped(mode, input(), 2, missingRuntime(mode));
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void shortQualityIsNeverPadded(String mode) throws IOException {
        Files.writeString(input(), RECORD + "@read2\nACGT\n+\nIII\n");
        checkStopped(mode, input(), 2, missingRuntime(mode));
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void differentDescriptionsDoNotDisambiguateDuplicateTokens(String mode) throws IOException {
        Files.writeString(input(), RECORD + "@read1 second\nTGCA\n+\nIIII\n");
        checkStopped(mode, input(), 2, missingRuntime(mode));
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void zeroTimeoutIsInvalid(String mode) throws IOException {
        checkStopped(mode, Files.writeString(input(), RECORD), 2, "--timeout", "0");
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void unknownOptionCannotStartAnAnalysis(String mode) throws IOException {
        String errors = invoke(mode, Files.writeString(input(), RECORD), 2, "--unknown", "yes");
        assertTrue(errors.contains("FAIL2"), errors);
        assertFalse(Files.exists(output()));
    }

    @ParameterizedTest
    @ValueSource(strings = {"porechop", "hifi"})
    void existingDirectoryIsPreserved(String mode) throws IOException {
        Path existing = Files.writeString(Files.createDirectory(output()).resolve("summary.tsv"), "preserve");
        String errors = invoke(mode, Files.writeString(input(), RECORD), 2, missingRuntime(mode));
        assertTrue(errors.contains("FAIL2"), errors);
        assertEquals("preserve", Files.readString(existing));
        try (var files = Files.list(output())) {
            assertEquals(List.of(existing), files.toList());
        }
    }
}
