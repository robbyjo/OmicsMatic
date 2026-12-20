/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class UkbLociCliTest {
    @TempDir Path dir;

    private int run(Path input) throws Exception {
        try (PrintStream sink = new PrintStream(OutputStream.nullOutputStream())) {
            return UkbLociCli.run(new String[]{"--out", dir.resolve("out").toString(),
                    "--input", input.toString()}, sink, sink);
        }
    }

    @Test void missingInputGivesNextSteps() throws Exception {
        assertEquals(3, run(dir.resolve("missing")));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("out/loci.tsv")));
    }

    @Test void neverOverwritesACompletedResult() throws Exception {
        Path p = Files.writeString(dir.resolve("input"), "trait\tchrom\tpos\tid\tp\nA\t1\t7\tv\t1e-12\n");
        assertEquals(0, run(p));
        assertTrue(Files.readString(dir.resolve("out/manifest.yaml")).contains(FollowupSupport.hash(p)));
        String report = Files.readString(dir.resolve("out/loci.tsv"));
        Files.writeString(p, "wrong");
        assertEquals(2, run(p));
        assertEquals(report, Files.readString(dir.resolve("out/loci.tsv")));
    }

    @Test void strictThresholdCanLeaveNoResult() throws Exception {
        Path p = Files.writeString(dir.resolve("input"), "trait\tchrom\tpos\tid\tp\nA\t1\t7\tv\t5e-8\n");
        assertEquals(0, run(p));
        assertTrue(Files.readString(dir.resolve("out/analysis-status.json")).contains("NO_RESULT"));
        assertEquals(1, Files.readAllLines(dir.resolve("out/loci.tsv")).size());
    }

    @Test void invalidLateInputDoesNotPublishNumericReports() throws Exception {
        Path p = Files.writeString(dir.resolve("input"), "trait\tchrom\tpos\tid\tp\nA\t1\t7\tv\t0.1\nA\t2\t7\tw\t-1\n");
        assertEquals(2, run(p));
        assertTrue(Files.readString(dir.resolve("out/WARNINGS.md")).contains("FAIL2"));
        try (var files = Files.list(dir.resolve("out"))) {
            assertTrue(files.noneMatch(f -> f.getFileName().toString().endsWith(".tsv")));
        }
    }
}
