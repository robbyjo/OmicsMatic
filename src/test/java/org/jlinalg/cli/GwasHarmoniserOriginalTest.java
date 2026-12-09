/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class GwasHarmoniserOriginalTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    private int run(String... args) {
        try (var stream = new PrintStream(messages)) {
            return GwasHarmoniserOriginal.run(args, stream, stream);
        }
    }
    @Test void packageAndHelp() {
        assertEquals(0, run("--help"));
        assertTrue(messages.toString().contains("--metadata"));
        assertNotNull(GwasHarmoniserOriginal.class.getResource("/org/jlinalg/cli/gwas-harmoniser-original.py"));
    }
    @Test void missingPythonSkipsWithoutProducts() throws Exception {
        Path table = Files.writeString(dir.resolve("table.tsv"), "example\n");
        Path out = dir.resolve("result");
        assertEquals(3, run("--stage", "aligned", "--sumstats", table.toString(), "--reference", table.toString(),
                "--source", dir.toString(), "--python", dir.resolve("missing-python").toString(), "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_original.sh"));
        assertFalse(Files.exists(out.resolve("harmonised.tsv")));
    }
    @Test void malformedStageAndConflictingOptionsFail() throws Exception {
        assertEquals(2, run("--stage","other","--out",dir.resolve("bad").toString()));
        Path table = Files.writeString(dir.resolve("input.tsv"), "example\n");
        Path out = dir.resolve("conflict");
        assertEquals(2, run("--stage","aligned","--sumstats",table.toString(),"--reference",table.toString(),
                "--source",dir.toString(),"--chromosomes","1","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("failed"));
    }
}
