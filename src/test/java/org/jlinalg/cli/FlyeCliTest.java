/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class FlyeCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String... options) {
        try (var out = new PrintStream(messages)) { return FlyeCli.run(options, out, out); }
    }

    private int legacy(String target, String... options) {
        List<String> args = new ArrayList<>(List.of("assemble-original", "--read-type", "nano-raw", "--genome-size", "160k"));
        args.addAll(List.of(options));
        args.addAll(List.of("--out", dir.resolve(target).toString()));
        return run(args.toArray(String[]::new));
    }

    @Test void helpIncludesBothOperationsAndOriginalProducts() {
        assertEquals(0, run("--help"));
        for (String word : List.of("flye inspect", "assemble-original", "assembly_info.txt", "--reads-list", "2.9-b1768"))
            assertTrue(messages.toString().contains(word), word);
        assertEquals(2, run("unknown"));
    }

    @Test void legacyReleaseRequiresSizeAndRejectsNewReadModes() {
        assertEquals(2, run("assemble-original", "--read-type", "nano-raw", "--reads", "absent", "--out", dir.resolve("a").toString()));
        assertTrue(messages.toString().contains("--genome-size"));
        assertEquals(2, run("assemble-original", "--read-type", "nano-hq", "--genome-size", "1m",
                "--out", dir.resolve("b").toString()));
        assertTrue(messages.toString().contains("Unsupported --read-type"));
    }

    @Test void readRosterIsRelativeAndRejectsDuplicateFiles() throws Exception {
        Files.writeString(dir.resolve("first.fastq"), "@one\nAC\n+\nII\n");
        Path roster = Files.writeString(dir.resolve("reads.lst"), "first.fastq\n./first.fastq\n");
        assertEquals(2, legacy("duplicate", "--reads-list", roster.toString()));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("Duplicate read file"));
        assertEquals(2, legacy("both", "--reads-list", roster.toString(), "--reads", "first.fastq"));
        Path blank = Files.writeString(dir.resolve("empty.list"), "\n");
        assertEquals(2, legacy("empty", "--reads-list", blank.toString()));
    }

    @Test void explicitMissingRuntimeOrInputReturnsActionableSkip() throws Exception {
        Path read = Files.writeString(dir.resolve("reads.fa"), ">one\nACGT\n");
        assertEquals(3, legacy("bin", "--reads", read.toString(), "--executable", dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("bin/WARNINGS.md")).contains("--executable"));
        assertEquals(3, legacy("input", "--reads", dir.resolve("absent.fa").toString()));
        assertFalse(Files.exists(dir.resolve("input/assembly.fasta")));
        assertTrue(Files.readString(dir.resolve("input/analysis-status.json")).contains("skipped"));
    }

    @Test void numericAndVersionErrorsPrecedeLaunching() {
        int index = 0;
        for (String[] x : new String[][]{{"--threads","129"},{"--iterations","11"},{"--min-overlap","999"},
                {"--min-overlap","10001"},{"--runtime-version","2.10"},{"--timeout-seconds","0"}})
            assertEquals(2, legacy("invalid" + index++, "--reads", "absent", x[0], x[1]), x[0]);
        assertEquals(2, run("assemble-original", "--read-type", "nano-raw", "--genome-size", "0.0k",
                "--out", dir.resolve("zero").toString()));
    }

    @Test void paperOptionsRequireTheMatchingEditionTechnologyAndNumericDomain() throws Exception {
        assertEquals(2, legacy("wrong-hifi", "--reads", "absent", "--hifi-error", "0.003"));
        assertTrue(Files.readString(dir.resolve("wrong-hifi/WARNINGS.md")).contains("pacbio-hifi"));
        assertEquals(2, legacy("wrong-cutoff", "--reads", "absent", "--runtime-version", "2.8.1", "--min-read-cov-cutoff", "12"));
        assertTrue(Files.readString(dir.resolve("wrong-cutoff/WARNINGS.md")).contains("2.9"));
        assertEquals(2, legacy("malformed-meta", "--reads", "absent", "--meta", "perhaps"));
        assertEquals(2, legacy("negative-cutoff", "--reads", "absent", "--runtime-version", "2.9.3", "--min-read-cov-cutoff", "-1"));
        assertEquals(2, run("assemble-original", "--read-type", "pacbio-hifi", "--runtime-version", "2.8.1",
                "--hifi-error", "1.1", "--out", dir.resolve("invalid-rate").toString()));
    }

    @Test void existingOutputsRemainIntact() throws Exception {
        Path out = Files.createDirectory(dir.resolve("used"));
        Files.writeString(out.resolve("data"), "original");
        assertEquals(2, legacy("used", "--reads", "missing"));
        assertEquals("original", Files.readString(out.resolve("data")));
    }
}
