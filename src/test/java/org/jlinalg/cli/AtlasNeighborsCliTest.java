/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class AtlasNeighborsCliTest {
    @TempDir Path tmp;

    @Test void sharedNeighborWeightUsesTheSquaredUnionFraction() {
        assertEquals(0.0, AtlasNeighborsCli.weight(0, 100));
        assertEquals(1.0, AtlasNeighborsCli.weight(100, 100));
        assertEquals(1.0 / 9, AtlasNeighborsCli.weight(50, 100), 1e-14);
    }

    private String file(String name, String text) throws IOException {
        return Files.writeString(tmp.resolve(name), text).toString();
    }

    private void expect(int code, String issue, String... args) throws IOException {
        var o = new ArrayList<>(List.of(args));
        var root = tmp.resolve("result-" + UUID.randomUUID());
        o.addAll(List.of("--python", tmp.resolve("missing-python.exe").toString(), "--out", root.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) {
            assertEquals(code, AtlasNeighborsCli.run(o.toArray(String[]::new), out, out), bytes::toString);
        }
        assertTrue(bytes.toString().contains(issue), bytes::toString);
        assertTrue(Files.readString(root.resolve("WARNINGS.md")).contains(issue));
        assertTrue(Files.readString(root.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        try (var files = Files.list(root)) {
            assertFalse(files.anyMatch(f -> f.toString().endsWith(".tsv")));
        }
        assertFalse(Files.exists(root.resolve("work")));
    }

    @Test void validatesSharedOrderedAxesBeforeLaunching() throws IOException {
        String ref = file("ref.tsv", "cell\tx\ty\nr\t1\t2\n");
        String q = file("q.tsv", "cell\ty\tx\nq\t1\t2\n");
        expect(2, "identical ordered axes", "query", "--reference", ref, "--query", q);
        expect(2, "31 reference cells", "query", "--reference", ref, "--query", ref);
    }

    @Test void rejectsNoncontiguousBatchesAndMalformedMatrices() throws IOException {
        String h = "cell\tbatch\tx\n";
        expect(2, "contiguous", "integrate", "--input", file("split.tsv", h + "a\t1\t1\nb\t2\t2\nc\t1\t3\n"));
        expect(2, "Duplicate cell", "integrate", "--input", file("dup.tsv", h + "c\t1\t1\nc\t2\t2\n"));
        expect(2, "FAIL2", "integrate", "--input", file("nan.tsv", h + "c\t1\tNaN\nd\t2\t1\n"), "--k", "1");
    }

    @Test void skipsWhenTheSelectedPythonIsMissing() throws IOException {
        String pcs = file("pcs.tsv", "cell\tbatch\tPC1\nc1\tx\t0.5\nc2\ty\t1.5\n");
        expect(3, "SKIP3", "integrate", "--input", pcs, "--k", "1");
    }
}
