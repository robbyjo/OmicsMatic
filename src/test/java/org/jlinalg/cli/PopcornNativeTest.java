/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.*;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PopcornNativeTest {
    @TempDir Path tmp;
    private final ByteArrayOutputStream err = new ByteArrayOutputStream();
    private Map<String,Object> request;
    private Path file, run;

    @BeforeEach @SuppressWarnings("unchecked")
    void create() throws Exception {
        file = tmp.resolve("input.json");
        run = tmp.resolve("result");
        request = (Map<String,Object>)PopcornToolsCli.example("native");
        request.put("references", List.of(tmp.resolve("one").toString(), tmp.resolve("two").toString()));
        for (String name : List.of("one", "two")) {
            Files.write(tmp.resolve(name + ".bed"), new byte[]{108, 27, 1, (byte)240, (byte)204});
            Files.writeString(tmp.resolve(name + ".bim"), "1\ta\t0\t100\tA\tC\n1\tb\t0\t200\tA\tG\n");
            Files.writeString(tmp.resolve(name + ".fam"), "F a 0 0 0 -9\nF b 0 0 0 -9\nF c 0 0 0 -9\nF d 0 0 0 -9\n");
        }
    }

    private int execute(String... args) {
        err.reset();
        return PopcornToolsCli.run(args, new PrintStream(OutputStream.nullOutputStream()), new PrintStream(err));
    }

    private int compute() throws Exception {
        Files.writeString(file, NextflowJson.json(request));
        return execute("--engine", "native", "--request", file.toString(), "--out", run.toString());
    }

    private int replay(String path) {
        return execute("--engine", "native", "--verify", run.toString(), "--scratch", tmp.resolve(path).toString());
    }

    @Test void exactRowsWarningReplayAndOutputProtection() throws Exception {
        assertEquals(0, compute(), err.toString());
        assertTrue(err.toString().contains("WARNING ZERO LD"));
        assertEquals(List.of("1.0\t100.0\ta\tA\tC\t0.5\t0.5\t0.5\t0.5\t1.0",
                "1.0\t200.0\tb\tA\tG\t0.5\t0.5\t0.5\t0.5\t1.0"), Files.readAllLines(run.resolve("scores.tsv")));
        assertEquals("a\t1\t0.5", Files.readAllLines(run.resolve("SENSITIVITY.tsv")).get(1));
        assertEquals(0, replay("check"), err.toString());
        assertEquals(2, compute());
        Files.writeString(run.resolve("scores.tsv"), "stale\n");
        assertEquals(2, replay("altered"));
        assertFalse(Files.exists(tmp.resolve("altered/COMPLETED.json")));
    }

    @Test void replayDetectsChangedInputsEvenWhenScoresStayIdentical() throws Exception {
        request.put("profile", "Popcorn-1.0-3c21c41f");
        assertEquals(0, compute(), err.toString());
        Path fam = tmp.resolve("one.fam");
        Files.writeString(fam, Files.readString(fam).replace("F a", "F e"));
        assertEquals(2, replay("changed"));
        assertTrue(err.toString().contains("AUDIT.json"));
        Files.writeString(run.resolve("unknown"), "");
        assertEquals(2, replay("extra"));
    }

    @Test void skipMissingFilesAndRejectAmbiguousOptions() throws Exception {
        request.put("h2weight", true);
        assertEquals(3, compute(), err.toString());
        assertTrue(err.toString().contains("SKIP3") && err.toString().contains("one.h2weight"));
        request.put("correlation", "genetic-effect");
        assertEquals(2, compute());
        request.put("h2weight", false);
        request.put("from_bp", 10);
        assertEquals(2, compute());
        request.put("from_bp", null);
        request.put("maf", .5);
        assertEquals(2, compute());
        request.put("maf", .01);
        request.put("mode", "fit");
        assertEquals(2, compute());
        assertFalse(Files.exists(run));
    }
}
