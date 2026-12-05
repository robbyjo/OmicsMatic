/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class Sce2gOriginalCliTest {
    @TempDir Path tmp;

    @Test void missingReferenceSkipsWithoutScores() throws Exception {
        Path input=Files.writeString(tmp.resolve("table.tsv"),"CellType\nA\n");
        Path output=tmp.resolve("missing");
        var terminal=new ByteArrayOutputStream();
        try (var stream=new PrintStream(terminal)) {
            assertEquals(3,Sce2gOriginalCli.run(new String[]{"--model","atac","--features",input.toString(),
                    "--reference",tmp.resolve("absent").toString(),"--out",output.toString()},stream,stream));
        }
        assertTrue(terminal.toString().contains("SKIP3."));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("--reference"));
        assertFalse(Files.exists(output.resolve("results")));
    }

    @Test void unsupportedPickleModelFailsBeforeTheRuntimeStarts() throws Exception {
        Path output=tmp.resolve("unknown");
        var terminal=new ByteArrayOutputStream();
        try (var stream=new PrintStream(terminal)) {
            assertEquals(2,Sce2gOriginalCli.run(new String[]{"--model","unverified.pkl","--features","missing",
                    "--out",output.toString()},stream,stream));
        }
        assertTrue(terminal.toString().contains("FAIL2."));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("multiome or atac"));
        assertFalse(Files.exists(output.resolve("results")));
    }
}
