/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class SaintqCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, SaintqCli.run(options.toArray(String[]::new),log,log), bytes::toString);
        }
        assertTrue(Files.exists(out.resolve("analysis-status.json")));
        if (expected != 0) {
            assertTrue(bytes.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            try (var files = Files.list(out)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private String scores(String body) throws IOException {
        return Files.writeString(dir.resolve("input.tsv"),"Bait\tPrey\tAvgP\tBFDR\n"+body).toString();
    }

    @Test void excludesTiesAndKeepsOrder() throws Exception {
        Path result = check(0,"select","--scores",scores(
                "B\tZ\t1\t0\nB\tY\t.98\t0.0025\nC\tZ\t.999\t2.4e-3\n"));
        assertEquals(List.of("Bait\tPrey\tAvgP\tBFDR","B\tZ\t1\t0","C\tZ\t.999\t2.4e-3"),
                Files.readAllLines(result.resolve("selected.tsv")));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("1 ties"));
    }
    @Test void emptySelectionKeepsHeader() throws Exception {
        Path result = check(0,"select","--scores",scores("B\tX\t1\t.04\n"),"--bfdr",".04");
        assertEquals(1,Files.readAllLines(result.resolve("selected.tsv")).size());
    }
    @Test void rejectsDuplicatePair() throws Exception {
        check(2,"select","--scores",scores("B\tX\t1\t0\nB\tX\t.2\t.3\n"));
    }
    @Test void failsAfterPartialSelection() throws Exception {
        check(2,"select","--scores",scores("B\tX\t1\t0\nB\tY\tNaN\t.9\n"));
    }
    @Test void rejectsNegativeBfdr() throws Exception {
        check(2,"select","--scores",scores("B\tX\t1\t-.5\n"));
    }
    @Test void invalidLimit() throws Exception {
        check(2,"select","--scores",scores("B\tX\t1\t0\n"),"--bfdr","1.1");
    }
    @Test void missingRuntime() throws Exception {
        check(3,"score","--matrix",scores("ignored\n"));
    }
    @Test void wrongExecutable() throws Exception {
        String file = scores("ignored\n");
        check(2,"score","--matrix",file,"--executable",file);
    }
    @Test void noScores() throws Exception {
        check(2,"select","--scores",scores(""));
    }
}
