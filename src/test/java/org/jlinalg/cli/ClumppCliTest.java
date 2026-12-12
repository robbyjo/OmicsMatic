/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ClumppCliTest {
    @TempDir Path dir;

    private Path input(String name, String text) throws Exception {
        Path file = dir.resolve(name);
        Files.writeString(file, text);
        return file;
    }

    private int run(Path manifest, String output, String... extra) {
        var args = new java.util.ArrayList<>(List.of("align", "--runs", manifest.toString(),
                "--out", dir.resolve(output).toString()));
        args.addAll(List.of(extra));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return ClumppCli.run(args.toArray(String[]::new), stream, stream);
        }
    }

    @Test void matchesPeopleAndColumnsBeforeAveraging() throws Exception {
        input("a.Q", "1 0\n0 1\n0.7 0.3\n");
        input("b.Q", "1 0\n0.3 0.7\n0 1\n");
        input("a.ids", "x\ny\nz\n");
        input("b.ids", "y\nz\nx\n");
        Path runs = input("runs.tsv", "run\tq\tsamples\nfirst\ta.Q\ta.ids\nsecond\tb.Q\tb.ids\n");
        Path weights = input("sizes", "2\n1\n4\n");
        assertEquals(0, run(runs, "fit", "--method", "full-search", "--weights", weights.toString()));
        var result = dir.resolve("fit");
        assertEquals(List.of("1.0\t0.0", "0.0\t1.0", "0.7\t0.3"), Files.readAllLines(result.resolve("consensus.Q")));
        assertEquals(Files.readString(result.resolve("consensus.Q")), Files.readString(result.resolve("aligned/run-2.Q")));
        assertEquals(List.of("x","y","z"), Files.readAllLines(result.resolve("samples.tsv")));
        assertTrue(Files.readString(result.resolve("permutations.tsv")).contains("2\tsecond\t1\t2"));
        assertTrue(Files.readString(result.resolve("manifest.yaml")).contains(FollowupSupport.hash(weights)));
        assertEquals(2, run(runs, "fit"));
    }

    @Test void reportsUnknownSampleOrderAndMissingInputs() throws Exception {
        input("a.Q", "0.9 0.1\n");
        Path runs = input("runs.tsv","run\tq\none\ta.Q\ntwo\tb.Q\n");
        assertEquals(3, run(runs,"missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("Q matrix"));
        assertFalse(Files.exists(dir.resolve("missing/consensus.Q")));
        input("b.Q","0.1 0.9\n");
        assertEquals(0, run(runs,"fit","--orders","1"));
        assertTrue(Files.readString(dir.resolve("fit/WARNINGS.md")).contains("Sample IDs"));
    }

    @Test void mismatchedOrDuplicatePeopleFailWithoutPublishingScientificResults() throws Exception {
        input("a.Q","0.6 0.4\n0.9 0.1\n");
        input("a.ids","x\ny\n");
        input("b.ids","x\nz\n");
        Path runs = input("runs.tsv","run\tq\tsamples\none\ta.Q\ta.ids\ntwo\ta.Q\tb.ids\n");
        assertEquals(2,run(runs,"mismatch"));
        assertFalse(Files.exists(dir.resolve("mismatch/aligned")));
        input("b.ids","x\nx\n");
        assertEquals(2,run(runs,"duplicate"));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("distinct"));
    }
}
