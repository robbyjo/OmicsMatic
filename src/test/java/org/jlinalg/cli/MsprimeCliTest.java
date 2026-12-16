/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MsprimeCliTest {
    @TempDir Path temp;

    private int invoke(Path output, String... options) {
        var args = new ArrayList<>(List.of("simulate-original", "--runtime-version", "1.3.4", "--out", output.toString()));
        args.addAll(List.of(options));
        try (var stream = new PrintStream(new ByteArrayOutputStream(), true, StandardCharsets.UTF_8)) {
            return MsprimeCli.run(args.toArray(String[]::new), stream, stream);
        }
    }

    @Test void helpIdentifiesSeededUpstreamAndTreeOutputs() {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(0, MsprimeCli.run(new String[]{"simulate-original","--help"}, stream, stream));
            assertEquals(2, MsprimeCli.run(new String[]{"unknown"}, stream, stream));
        }
        assertTrue(bytes.toString(StandardCharsets.UTF_8).contains("replicate-000001.trees"));
        assertNotNull(MsprimeCli.class.getResource("/org/jlinalg/msprime/simulate.py"));
    }

    @Test void missingInputProvidesRestorationInstructions() throws Exception {
        Path out = temp.resolve("missing");
        assertEquals(3, invoke(out, "--model", temp.resolve("absent.json").toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("readable JSON demographic model"));
        assertFalse(Files.exists(out.resolve("model.json")));
    }

    @Test void absentInterpreterMeansSkippedWithNoScientificProducts() throws Exception {
        Path model = Files.writeString(temp.resolve("model.json"), "{}");
        Path out = temp.resolve("result");
        assertEquals(3, invoke(out, "--model", model.toString(), "--python", temp.resolve("absent-python").toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Supply --python"));
        assertFalse(Files.exists(out.resolve("replicate-000001.trees")));
        assertFalse(Files.exists(out.resolve("runtime-worker.py")));
    }

    @Test void unknownEditionFailsAndKeepsTheRequestedOutputIntact() throws Exception {
        Path out = temp.resolve("edition");
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(2, MsprimeCli.run(new String[]{"simulate-original","--runtime-version","1.0","--out",out.toString()},stream,stream));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("verified --runtime-version 1.3.4"));
        assertFalse(Files.exists(out.resolve("replicates.tsv")));
    }
}
