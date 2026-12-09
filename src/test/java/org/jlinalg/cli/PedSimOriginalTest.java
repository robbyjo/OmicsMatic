/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PedSimOriginalTest {
    @TempDir Path root;
    private final ByteArrayOutputStream text = new ByteArrayOutputStream();
    private int run(String... args) {
        try (var out = new PrintStream(text)) { return PedSimOriginal.run("simulate-original",args,out,out); }
    }

    @Test void helpShowsTheThreeCrossoverModels() {
        assertEquals(0,run("--help"));
        for (String option : new String[]{"--interference","--poisson","--fixed-crossovers","--vcf","--release"})
            assertTrue(text.toString().contains(option));
    }

    @Test void missingBinaryWritesRecoveryInstructions() throws Exception {
        Path dir = root.resolve("missing");
        assertEquals(3,run("--ped-sim",root.resolve("absent").toString(),"--out",dir.toString()));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("PED_SIM_BIN"));
        assertFalse(Files.exists(dir.resolve("simulation.seg")));
    }

    @Test void unavailableSupplementaryVersionCannotRunAnotherRelease() throws Exception {
        Path dir = root.resolve("archival");
        assertEquals(3,run("--release","1.0.6","--out",dir.toString()));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("1.0.6"));
        assertFalse(Files.exists(dir.resolve("simulation.seg")));
    }

    @Test void rejectsTypoAndInvalidRelease() throws Exception {
        assertEquals(2,run("--poisson-errors"));
        Path dir = root.resolve("unknown");
        assertEquals(2,run("--release","latest","--out",dir.toString()));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("FAIL2"));
    }
}
