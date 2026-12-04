/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class CommotCliTest {
    @TempDir Path dir;

    @Test void normalDispatcherDescribesCoordinateUnits() {
        var bytes = new ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"commot", "--help", "--no-config"}, out, out));
        }
        assertTrue(bytes.toString().contains("coordinate units"));
    }

    @Test void missingInterpreterPublishesSkipAndBothInputDigests() throws Exception {
        Path input = Files.writeString(dir.resolve("section.h5ad"), "fixture");
        Path pairs = Files.writeString(dir.resolve("pairs.tsv"), "ligand\treceptor\tpathway\n");
        Path out = dir.resolve("attempt");
        String[] args = {"commot", "--input", input.toString(), "--ligrec", pairs.toString(), "--distance", "500",
                "--python", dir.resolve("absent-python").toString(), "--out", out.toString(), "--no-config"};
        assertEquals(3, JLinAlgCli.run(args));
        String manifest = Files.readString(out.resolve("manifest.yaml"));
        assertTrue(manifest.contains("analysis_status: skipped"));
        assertTrue(manifest.contains(FollowupSupport.hash(input)));
        assertTrue(manifest.contains(FollowupSupport.hash(pairs)));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--python"));
        assertFalse(Files.exists(out.resolve("results")));
        assertFalse(Files.exists(out.resolve("work")));
        assertEquals(2, JLinAlgCli.run(args));
        assertEquals(manifest, Files.readString(out.resolve("manifest.yaml")));
    }

    @Test void invalidDistanceAndExpressionFractionFailBeforeStartingPython() throws Exception {
        Path input = Files.writeString(dir.resolve("section.h5ad"), "fixture");
        for (String distance : new String[]{"0", "-1", "Infinity", "NaN"}) {
            Path out = dir.resolve("distance-" + distance);
            assertEquals(2, CommotCli.run(new String[]{"--input", input.toString(), "--distance", distance,
                    "--out", out.toString()}, System.out, System.err));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("distance"));
            assertFalse(Files.exists(out.resolve("results")));
        }
        Path out = dir.resolve("fraction");
        assertEquals(2, CommotCli.run(new String[]{"--input", input.toString(), "--distance", "500", "--min-cell-pct",
                "1.1", "--out", out.toString()}, System.out, System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("min-cell-pct"));
        assertFalse(Files.exists(out.resolve("commot.log")));
    }
}
