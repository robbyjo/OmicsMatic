/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class JuicerMapResolutionCliTest {
    @TempDir Path temporary;
    private int run(String... args) { return JuicerMapResolutionCli.run(args, new PrintStream(new ByteArrayOutputStream()), new PrintStream(new ByteArrayOutputStream())); }
    @Test void helpNamesTheScopedComponentAndBothGenomeProfiles() {
        var bytes = new ByteArrayOutputStream(); assertEquals(0, JuicerMapResolutionCli.run(new String[]{"--help"}, new PrintStream(bytes), System.err));
        String help = bytes.toString(); assertTrue(help.contains("original-hg19")); assertTrue(help.contains("declared-reference")); assertTrue(help.contains("does not execute Juicer"));
    }
    @Test void incompleteOptionsNeverCreateOutput() {
        Path out = temporary.resolve("out"); assertEquals(2, run("--out", out.toString())); assertFalse(Files.exists(out));
    }
    @Test void repeatedOptionsNeverCreateOutput() {
        Path out = temporary.resolve("out"); assertEquals(2, run("--out", out.toString(), "--out", out.toString())); assertFalse(Files.exists(out));
    }
    @Test void existingOutputIsKeptByteForByte() throws Exception {
        Path out = Files.createDirectory(temporary.resolve("out")); Path marker = Files.writeString(out.resolve("marker.txt"), "keep original");
        assertEquals(2, run("--verify", temporary.resolve("missing").toString(), "--out", out.toString())); assertEquals("keep original", Files.readString(marker)); try (var files = Files.list(out)) { assertEquals(1, files.count()); }
    }
    @Test void unsupportedProfileSkipsWithProminentRemedyAndNoCompletion() throws Exception {
        Path out = temporary.resolve("out");
        assertEquals(3, run("--input-type", "hic", "--input", temporary.resolve("input").toString(), "--chrom-sizes", temporary.resolve("refs").toString(), "--profile", "original-hg19", "--out", out.toString()));
        assertFalse(Files.exists(out.resolve("COMPLETED.json"))); assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("REQUIRED ACTION")); assertTrue(Files.readString(out.resolve("FAILURE.json")).contains("SKIP3"));
    }
    @Test void outputMayNotContainTheOriginalInput() {
        Path out = temporary.resolve("out"); assertEquals(2, run("--input-type", "coverage", "--input", out.resolve("input").toString(), "--chrom-sizes", temporary.resolve("refs").toString(), "--profile", "original-hg19", "--out", out.toString())); assertFalse(Files.exists(out));
    }
}
