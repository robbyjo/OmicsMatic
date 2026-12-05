/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class TangramCliTest {
    @TempDir Path temp;

    private int run(String output, String... extra) throws Exception {
        Path input = temp.resolve("supplied.h5ad");
        if (!Files.exists(input)) Files.writeString(input, "unused by these preflight tests");
        var args = new ArrayList<>(List.of("tangram", "--out", temp.resolve(output).toString(),
                "--reference", input.toString(), "--spatial", input.toString(),
                "--python", temp.resolve("missing-python").toString()));
        args.addAll(List.of(extra));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return JLinAlgCli.run(args.toArray(String[]::new), sink, sink);
        }
    }

    @Test void missingRuntimeReportsHowToInstallAndSkipsScientificOutputs() throws Exception {
        assertEquals(3, run("skipped", "--mode", "clusters", "--annotation", "type"));
        String warning = Files.readString(temp.resolve("skipped/WARNINGS.md"));
        assertTrue(warning.contains("SKIPPED"));
        assertTrue(warning.contains("--python"));
        assertFalse(Files.exists(temp.resolve("skipped/results")));
    }

    @Test void rejectsIncompatiblePreprocessingAndIncompleteClusterOptions() throws Exception {
        assertEquals(2, run("panel", "--prepared", "true", "--rank-markers", "100", "--annotation", "type"));
        assertTrue(Files.readString(temp.resolve("panel/WARNINGS.md")).contains("at most one"));
        assertEquals(2, run("annotation", "--mode", "clusters"));
        assertTrue(Files.readString(temp.resolve("annotation/WARNINGS.md")).contains("--annotation"));
    }
}
