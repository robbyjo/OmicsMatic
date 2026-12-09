/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class MatchItOriginalTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String... args) {
        try (var stream = new PrintStream(messages)) { return MatchItOriginal.run(args,stream,stream); }
    }
    private Path data() throws Exception {
        Path p = dir.resolve("units.tsv");
        Files.writeString(p,"id\ty\tGC\nA\t1\t0.5\nB\t0\t0.5\n");
        return p;
    }
    @Test void helpIncludesReleaseAndDriver() {
        assertEquals(0,run("--help"));
        assertTrue(messages.toString().contains("--release"));
        assertNotNull(MatchItOriginal.class.getResource("/org/jlinalg/cli/matchit-original.R"));
    }
    @Test void missingExecutableIsActionableSkip() throws Exception {
        Path result = dir.resolve("absent-runtime");
        assertEquals(3,run("--data",data().toString(),"--id","id","--treatment","y","--covariates","GC",
                           "--rscript",dir.resolve("absent-Rscript").toString(),"--out",result.toString()));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("install_original.R"));
        assertFalse(Files.exists(result.resolve("pairs.tsv")));
    }
    @Test void invalidReleaseFailsBeforeStartingR() throws Exception {
        Path result = dir.resolve("bad-release");
        assertEquals(2,run("--data",data().toString(),"--id","id","--treatment","y","--covariates","GC",
                           "--release","unknown","--rscript",dir.resolve("absent").toString(),"--out",result.toString()));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("Unsupported --release"));
        assertFalse(Files.exists(result.resolve("units.tsv")));
    }
}
