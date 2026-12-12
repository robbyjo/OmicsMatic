/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PyWgcnaCliTest {
    @TempDir Path root;
    private final ByteArrayOutputStream text = new ByteArrayOutputStream();
    private final PrintStream stream = new PrintStream(text, true, StandardCharsets.UTF_8);

    private int run(String... args) {
        return PyWgcnaCli.run(args, stream, stream);
    }

    @Test void advertisesOriginalAndNativeMethodsAndRejectsUnknownOptions() {
        assertEquals(0, run("--help"));
        assertTrue(text.toString(StandardCharsets.UTF_8).contains("pywgcna network"));
        assertEquals(0, run("modules", "--help"));
        assertTrue(text.toString(StandardCharsets.UTF_8).contains("PyWGCNA==2.2.1"));
        assertEquals(2, run("unexpected"));
        assertEquals(2, run("modules", "--tom-type", "signed", "--out", "unused"));
        assertEquals(2, run("modules", "--expression", "unused", "--unknown", "x"));
    }

    @Test void unavailableExpressionWritesActionableSkipWithoutResults() throws Exception {
        Path result = root.resolve("missing input result");
        assertEquals(3, run("modules", "--expression", root.resolve("missing.tsv").toString(), "--out", result.toString()));
        assertTrue(Files.readString(result.resolve("status.tsv")).contains("modules\tskipped\t3"));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("--expression"));
        assertFalse(Files.exists(result.resolve("modules.tsv")));
    }

    @Test void missingInterpreterPreservesStatusAndRefusesToOverwriteIt() throws Exception {
        Path data = Files.writeString(root.resolve("input with spaces.tsv"), "sample\tA\ta\n01\t2\t3\n");
        Path result = root.resolve("module result");
        String[] args = {"modules", "--expression", data.toString(), "--out", result.toString(),
                "--python", root.resolve("missing runtime").toString(), "--no-config", "--no-log"};
        assertEquals(3, run(args));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("PyWGCNA==2.2.1"));
        assertFalse(Files.exists(result.resolve("original-work")));
        String status = Files.readString(result.resolve("status.tsv"));
        assertEquals(2, run(args));
        assertEquals(status, Files.readString(result.resolve("status.tsv")));
    }
}
