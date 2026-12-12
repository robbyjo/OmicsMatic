/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SprinterCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String... args) {
        try (var stream = new PrintStream(messages)) {
            return SprinterCli.run(args, stream, stream);
        }
    }

    private int summarize(Path input, String output) {
        return run("clone-proliferation", "--input", input.toString(), "--out", dir.resolve(output).toString());
    }

    @Test void reportsObservedFractionsAndExclusions() throws Exception {
        Path input = dir.resolve("annotations.tsv");
        Files.writeString(input, "SAMPLE\tCELL\tSPRINTER_CLONE\tSPRINTER_PHASE\ns1\ta\t1\tG1\ns1\tb\t1\tS\ns1\tc\t\tG1_G2\n");
        assertEquals(0, summarize(input, "result"));
        var values = Files.readAllLines(dir.resolve("result/clone-proliferation.tsv")).get(1).split("\t");
        assertEquals(0.5, Double.parseDouble(values[8]));
        assertTrue(Files.readString(dir.resolve("result/manifest.yaml")).contains(FollowupSupport.hash(input)));
        assertTrue(Files.readString(dir.resolve("result/WARNINGS.md")).contains("missing clone assignment: 1"));
        assertEquals(2, summarize(input, "result"));
    }

    @Test void handlesMissingAndUnusableInputDistinctly() throws Exception {
        Path input = dir.resolve("annotations.tsv");
        assertEquals(3, summarize(input, "missing"));
        assertFalse(Files.exists(dir.resolve("missing/clone-proliferation.tsv")));
        Files.writeString(input, "CELL\tSPRINTER_CLONE\tSPRINTER_PHASE\na\t\tS\n");
        assertEquals(3, summarize(input, "excluded"));
        assertTrue(Files.readString(dir.resolve("excluded/WARNINGS.md")).contains("resolved G1, S or G2"));
        Files.writeString(input, "CELL\tSPRINTER_CLONE\tSPRINTER_PHASE\na\t1\tG1\na\t1\tS\n");
        assertEquals(2, summarize(input, "invalid"));
        assertFalse(Files.exists(dir.resolve("invalid/clone-proliferation.tsv")));
    }

    @Test void routesUpstreamHelpWithoutStartingRuntime() {
        assertEquals(0, run("run-original", "--help", "--no-config", "--no-log"));
        assertTrue(messages.toString().contains("--python"));
    }
}
