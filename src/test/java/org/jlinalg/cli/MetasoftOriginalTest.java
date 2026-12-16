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

class MetasoftOriginalTest {
    @TempDir Path temp;

    private int execute(String... options) {
        var args = new ArrayList<>(List.of("analyze-original"));
        args.addAll(List.of(options));
        args.addAll(List.of("--out",temp.resolve("result").toString()));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return MetasoftOriginal.run(args.toArray(String[]::new),stream,stream);
        }
    }

    @Test void helpNamesLocalRuntimeAndInputOrder() {
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes)) {
            assertEquals(0,MetasoftOriginal.run(new String[]{"analyze-original","--help"},stream,stream));
        }
        assertTrue(bytes.toString().contains("--pvalue-table"));
        assertTrue(bytes.toString().contains("beta and SE"));
    }

    @Test void absentInputProducesActionableSkip() throws Exception {
        assertEquals(3,execute("--input",temp.resolve("missing").toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("--input"));
        assertFalse(Files.exists(temp.resolve("result/metasoft.out")));
    }

    @Test void missingPrivateRuntimeHasExplicitAction() throws Exception {
        Path input=Files.writeString(temp.resolve("input"),"rs1 0.1 0.2 0.4 0.3\n");
        assertEquals(3,execute("--input",input.toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("pass --jar"));
    }

    @Test void anotherJarIsNeverExecuted() throws Exception {
        Path input=Files.writeString(temp.resolve("input"),"rs1 0.1 0.2 0.4 0.3\n");
        Path jar=Files.writeString(temp.resolve("unrelated.jar"),"unrelated");
        Path table=Files.writeString(temp.resolve("table"),"unrelated");
        assertEquals(3,execute("--input",input.toString(),"--jar",jar.toString(),"--pvalue-table",table.toString()));
        assertTrue(Files.readString(temp.resolve("result/WARNINGS.md")).contains("Incorrect 2.0.1 SHA-256"));
        assertFalse(Files.exists(temp.resolve("result/metasoft.out")));
    }

    @Test void unsupportedFlagFails() {
        assertEquals(2,execute("--genome-build","GRCh38"));
    }
}
