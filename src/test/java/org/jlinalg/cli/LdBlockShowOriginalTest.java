/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LdBlockShowOriginalTest {
    @TempDir Path temp;
    private final ByteArrayOutputStream text = new ByteArrayOutputStream();

    private int run(String... args) {
        try (var output = new PrintStream(text)) { return LdBlockShowOriginal.run(args, output, output); }
    }

    @Test void originalHelpIdentifiesProductsAndDefaultMeasure() {
        assertEquals(0, run("plot-original", "--help"));
        assertTrue(text.toString().contains("D-prime and Gabriel"));
        assertTrue(text.toString().contains("result.TriangleV.gz"));
    }

    @Test void unknownSubcommandOrOptionFails() {
        assertEquals(2, run("unknown"));
        assertEquals(2, run("plot-original", "--bogus", "value"));
    }

    @Test void unavailableVcfProducesSkipAndNoMap() throws Exception {
        Path out = temp.resolve("output");
        assertEquals(3, run("plot-original", "--vcf", temp.resolve("missing").toString(), "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Restore readable --vcf"));
        assertFalse(Files.exists(out.resolve("result.svg")));
    }

    @Test void invalidRegionAndMeasureAreErrors() throws Exception {
        Path vcf = Files.writeString(temp.resolve("panel.vcf"), "header\n");
        assertEquals(2, run("plot-original", "--vcf", vcf.toString(), "--region", "11:5-1", "--out", temp.resolve("region").toString()));
        assertEquals(2, run("plot-original", "--vcf", vcf.toString(), "--region", "11:1-5", "--measure", "D",
                "--out", temp.resolve("measure").toString()));
    }

    @Test void missingOriginalProgramsAreActionable() throws Exception {
        Path input = Files.writeString(temp.resolve("panel.vcf"), "unused\n");
        Path out = temp.resolve("missing-bin");
        assertEquals(3, run("plot-original", "--vcf", input.toString(), "--region", "11:1-100",
                "--runtime-dir", temp.toString(), "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("ShowLDSVG"));
        assertFalse(Files.exists(out.resolve("result.blocks.gz")));
    }
}
