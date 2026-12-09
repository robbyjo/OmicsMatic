/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class LdHeatmapOriginalTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String... args) {
        try (var stream = new PrintStream(messages)) {
            return LdHeatmapOriginal.run(args, stream, stream);
        }
    }

    @Test void helpAndPackagedDriver() {
        assertEquals(0, run("--help"));
        assertTrue(messages.toString().contains("--matrix"));
        assertNotNull(LdHeatmapOriginal.class.getResource("/org/jlinalg/cli/ldheatmap-original.R"));
    }

    @Test void missingRuntimeProducesActionableSkip() throws Exception {
        Path matrix = dir.resolve("source.tsv");
        Files.writeString(matrix, "marker\ta\tb\na\t1\t0.2\nb\t0.2\t1\n");
        Path result = dir.resolve("missing");
        assertEquals(3, run("--matrix", matrix.toString(), "--rscript", dir.resolve("absent-Rscript").toString(), "--out", result.toString()));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("install_original.sh"));
        assertFalse(Files.exists(result.resolve("heatmap.pdf")));
    }

    @Test void rejectsConflictingInputsAndInvalidMeasure() throws Exception {
        Path matrix = dir.resolve("input.csv");
        Files.writeString(matrix, ",a,b\na,1,.1\nb,.1,1\n");
        assertEquals(2, run("--matrix", matrix.toString(), "--genotypes", matrix.toString(), "--out", dir.resolve("conflict").toString()));
        assertEquals(2, run("--matrix", matrix.toString(), "--measure", "signed-r", "--out", dir.resolve("measure").toString()));
        assertTrue(Files.readString(dir.resolve("measure/analysis-status.json")).contains("failed"));
    }
}
