/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class GastonCliTest {
    @TempDir Path temp;
    private final ByteArrayOutputStream stream = new ByteArrayOutputStream();

    int run(String... args) {
        try (var output = new PrintStream(stream)) {
            return GastonCli.run(args, output, output);
        }
    }

    @Test void originalHelpNamesGenuinePlotAndConfidenceBand() {
        assertEquals(0, run("qq-original", "--help"));
        assertTrue(stream.toString().contains("band.tsv"));
        assertTrue(stream.toString().contains("1.6"));
    }

    @Test void unknownOperationFails() {
        assertEquals(2, run("bad"));
    }

    @Test void absentInputSkips() throws Exception {
        Path out = temp.resolve("out");
        assertEquals(3, run("qq-original", "--input", temp.resolve("absent.tsv").toString(), "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("association table"));
        assertFalse(Files.exists(out.resolve("points.tsv")));
    }

    @Test void missingRuntimeAndLibrarySkip() throws Exception {
        Path input = temp.resolve("data.tsv");
        Files.writeString(input, "pop\tsnp\n1\t11\n2\t22\n");
        for (String opt : new String[]{"--rscript", "--r-library"}) {
            Path out = temp.resolve(opt.substring(2));
            assertEquals(3, run("qq-original", "--input", input.toString(), opt, temp.resolve("absent").toString(),
                    "--out", out.toString()));
            assertFalse(Files.exists(out.resolve("points.tsv")));
        }
    }

    @Test void rejectsUnknownOption() {
        assertEquals(2, run("qq-original", "--clip-negative", "true"));
    }
}
