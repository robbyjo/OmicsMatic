/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IgraphLouvainCliTest {
    @TempDir Path dir;

    @Test void missingRuntimeSkipsWithoutResultsAndProvidesRecovery() throws Exception {
        Path edges = dir.resolve("edges.tsv");
        Path output = dir.resolve("missing");
        Files.writeString(edges, "from\tto\na\tb\n");
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages)) {
            assertEquals(3, IgraphLouvainCli.run(new String[]{"--edges", edges.toString(), "--seed", "3",
                    "--rscript", dir.resolve("absent-Rscript").toString(), "--out", output.toString()}, stream, stream));
        }
        assertFalse(Files.exists(output.resolve("results")));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("--library"));
        assertTrue(messages.toString().contains("SKIP3"));
    }

    @Test void invalidResolutionsRejectBeforePublishing() {
        Path output = dir.resolve("invalid");
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages)) {
            assertEquals(2, IgraphLouvainCli.run(new String[]{"--edges", "unused.tsv", "--seed", "42",
                    "--resolutions", "1,-0.5", "--out", output.toString()}, stream, stream));
        }
        assertFalse(Files.exists(output));
        assertTrue(messages.toString().contains("nonnegative"));
    }
}
