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
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class AtlasFastqCliTest {
    @TempDir Path root;

    private Path input(String mode) {
        return root.resolve("synthetic input." + mode);
    }

    private Path output() {
        return root.resolve("conversion result");
    }

    private String invoke(String mode, int code, String... extra) {
        var args = new ArrayList<>(List.of(mode, "--input", input(mode).toString(), "--out", output().toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(code, AtlasFastqCli.run(args.toArray(String[]::new), stream, stream),
                    () -> log.toString(StandardCharsets.UTF_8));
        }
        return log.toString(StandardCharsets.UTF_8);
    }

    private void assertStopped(String mode, int code, String... extra) throws IOException {
        byte[] before = Files.exists(input(mode)) ? Files.readAllBytes(input(mode)) : null;
        String marker = code == 3 ? "SKIP3" : "FAIL2";
        String log = invoke(mode, code, extra);
        assertTrue(log.contains(marker), log);
        if (before == null) assertFalse(Files.exists(input(mode)));
        else assertArrayEquals(before, Files.readAllBytes(input(mode)));

        String status = Files.readString(output().resolve("analysis-status.json")).replaceAll("\\s+", "");
        assertTrue(status.contains("\"status\":\"" + (code == 3 ? "skipped" : "failed") + "\""), status);
        assertTrue(status.contains("\"exit_code\":" + code), status);
        assertTrue(Files.isRegularFile(output().resolve("manifest.yaml")));
        String warnings = Files.readString(output().resolve("WARNINGS.md"));
        assertTrue(warnings.contains(marker), warnings);
        for (String result : List.of("fastq", "files.tsv", "summary.tsv"))
            assertFalse(Files.exists(output().resolve(result)), result);
    }

    @Test void mainHelpNamesTheConvertersAndFailureCodes() {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"atlas-fastq", "--help"}, stream, stream));
        }
        String help = log.toString(StandardCharsets.UTF_8);
        for (String word : List.of("bam", "sra", "--input", "--out", "--executable", "SKIP3", "FAIL2"))
            assertTrue(help.contains(word), help);
    }

    @ParameterizedTest
    @ValueSource(strings = {"bam", "sra"})
    void missingInputSkips(String mode) throws IOException {
        assertStopped(mode, 3, "--executable", root.resolve("missing").toString());
    }

    @ParameterizedTest
    @ValueSource(strings = {"bam", "sra"})
    void missingExecutableOptionSkips(String mode) throws IOException {
        Files.writeString(input(mode), "placeholder");
        assertStopped(mode, 3);
    }

    @ParameterizedTest
    @ValueSource(strings = {"bam", "sra"})
    void absentExecutableSkipsEvenWithValidNumericOptions(String mode) throws IOException {
        Files.writeString(input(mode), "placeholder");
        assertStopped(mode, 3, "--executable", root.resolve("missing").toString(),
                "--r1-bases", "26", "--timeout", "30");
    }

    @ParameterizedTest
    @ValueSource(strings = {"bam", "sra"})
    void executableMustBeAFile(String mode) throws IOException {
        Files.writeString(input(mode), "placeholder");
        Path directory = Files.createDirectory(root.resolve("not a program"));
        assertStopped(mode, 3, "--executable", directory.toString());
    }

    @ParameterizedTest
    @ValueSource(strings = {"bam", "sra"})
    void emptyInputFailsBeforeLookingForConverter(String mode) throws IOException {
        Files.createFile(input(mode));
        assertStopped(mode, 2, "--executable", root.resolve("missing").toString());
    }

    @ParameterizedTest
    @ValueSource(strings = {"bam", "sra"})
    void zeroReadLengthFailsBeforeLookingForConverter(String mode) throws IOException {
        Files.writeString(input(mode), "placeholder");
        assertStopped(mode, 2, "--r1-bases", "0");
    }

    @ParameterizedTest
    @ValueSource(strings = {"bam", "sra"})
    void zeroTimeoutFailsBeforeLookingForConverter(String mode) throws IOException {
        Files.writeString(input(mode), "placeholder");
        assertStopped(mode, 2, "--timeout", "0");
    }

    @ParameterizedTest
    @ValueSource(strings = {"bam", "sra"})
    void existingOutputRemainsUntouched(String mode) throws IOException {
        Files.writeString(input(mode), "placeholder");
        Path original = Files.writeString(Files.createDirectory(output()).resolve("summary.tsv"), "preserve");
        String log = invoke(mode, 2, "--executable", root.resolve("missing").toString());
        assertTrue(log.contains("FAIL2"), log);
        assertEquals("preserve", Files.readString(original));
        try (var files = Files.list(output())) {
            assertEquals(List.of(original), files.toList());
        }
    }
}
