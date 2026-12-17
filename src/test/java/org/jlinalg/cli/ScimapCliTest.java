/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ScimapCliTest {
    @TempDir Path dir;

    private Path check(int expected, String... args) throws Exception {
        Path out = dir.resolve("out");
        var options = new ArrayList<>(List.of(args));
        options.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected, ScimapCli.run(options.toArray(String[]::new),log,log), bytes::toString);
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


    private Path cells(String lines) throws IOException {
        return Files.writeString(dir.resolve("cells.tsv"),"image\tcell\tx\ty\tphenotype\n"+lines);
    }
    @Test void boundarySelfAndCoincidence() throws Exception {
        Path in = cells("A\t1\t0\t0\tT\nA\t2\t30\t0\tB\nA\t3\t0\t0\tT\nB\t1\t0\t0\tX\n");
        Path out = check(0,"interactions","--cells",in.toString(),"--permutations","40");
        assertEquals(List.of("image\tcells\tisolated\tdirected_pairs","A\t3\t0\t6","B\t1\t1\t0"),
                Files.readAllLines(out.resolve("images.tsv")));
        var interactions = Files.readAllLines(out.resolve("interactions.tsv"));
        assertEquals(5,interactions.size());
        assertTrue(interactions.get(1).startsWith("A\tT\tT\t2\t"));
        assertTrue(interactions.get(4).startsWith("A\tB\tB\t0\t"));
    }

    @Test void noVariationIsNeutral() throws Exception {
        Path in = cells("A\t1\t0\t0\tT\nA\t2\t0\t0\tT\n");
        Path out = check(0,"interactions","--cells",in.toString());
        assertEquals("A\tT\tT\t2\t2.0\t0.0\t1.0\t1.0",Files.readAllLines(out.resolve("interactions.tsv")).get(1));
    }
    @Test void noConnections() throws Exception {
        check(2,"interactions","--cells",cells("X\t1\t0\t0\tT\nX\t2\t30.001\t0\tB\n").toString());
    }
    @Test void duplicateId() throws Exception {
        check(2,"interactions","--cells",cells("X\t1\t0\t0\tT\nX\t1\t2\t0\tB\n").toString());
    }
    @Test void badRadius() throws Exception {
        check(2,"interactions","--radius","0","--cells","unused");
    }
    @Test void missing() throws Exception {
        check(3,"interactions","--cells",dir.resolve("absent").toString());
    }
}
