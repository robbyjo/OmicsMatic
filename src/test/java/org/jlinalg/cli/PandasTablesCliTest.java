/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

import static org.junit.jupiter.api.Assertions.*;

class PandasTablesCliTest {
    @TempDir Path root;
    final ByteArrayOutputStream log = new ByteArrayOutputStream();

    private String run(int expected, String... args) {
        log.reset();
        try (var stream = new PrintStream(log, true, StandardCharsets.UTF_8)) {
            int actual = PandasTablesCli.run(args, stream, stream);
            String messages = log.toString(StandardCharsets.UTF_8);
            assertEquals(expected, actual, messages);
            return messages;
        }
    }

    @Test void helpIdentifiesSourceInputsAndRemediation() {
        String text = run(0, "--help");
        for (var key : List.of("P011", "P209", "R046", "--breakpoints", "--atlas", "--step", "SKIP3", "FAIL2"))
            assertTrue(text.contains(key));
    }

    @Test void missingObservationFileSkipsWithDurableDiagnostic() throws IOException {
        Path dir = root.resolve("skip");
        assertTrue(run(3, "atlas", "--atlas", root.resolve("missing.h5ad").toString(),
                "--out", dir.toString()).contains("SKIP3"));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("skipped"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(dir.resolve("summary.tsv")));
    }

    @Test void invalidOptionAndAbsentRequiredInputAreErrors() throws IOException {
        Path dir = root.resolve("bad");
        assertTrue(run(2, "atlas", "--step", "2", "--out", dir.toString()).contains("FAIL2"));
        assertFalse(Files.exists(dir));
        assertTrue(run(2, "breakpoints", "--out", dir.toString()).contains("--breakpoints"));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("FAIL2"));
        assertFalse(Files.exists(dir.resolve("predictions.tsv")));
    }

    @Test void malformedKnotsDoNotPublishPartialTable() throws IOException {
        Path dir = root.resolve("result");
        Path file = Files.writeString(root.resolve("map"), "1\ta\t0\t0\n1\tb\t1\t100\n2\tc\tbad\t4\n");
        assertTrue(run(2, "interpolate", "--map", file.toString(), "--out", dir.toString()).contains("FAIL2"));
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("failed"));
        assertFalse(Files.exists(dir.resolve("map.tsv")));
        assertFalse(Files.exists(dir.resolve("pending")));
    }

    @Test void freshOutputAndProvenanceAreEnforced() throws IOException {
        Path result = root.resolve("result");
        Path knots = Files.writeString(root.resolve("map"), "1\ta\t0\t0\n1\tb\t4\t100\n");
        String[] args = {"interpolate", "--map", knots.toString(), "--step", "1", "--out", result.toString()};
        run(0, args);
        var map = result.resolve("map.tsv");
        var manifest = Files.readString(result.resolve("manifest.yaml"));
        assertTrue(manifest.contains("P209"));
        assertTrue(manifest.contains(FollowupSupport.hash(knots)));
        assertTrue(manifest.contains(FollowupSupport.hash(map)));
        assertEquals(3, Files.readAllLines(map).size());
        String saved = Files.readString(map);
        assertTrue(run(2, args).contains("FAIL2"));
        assertEquals(saved, Files.readString(map));
    }
}
