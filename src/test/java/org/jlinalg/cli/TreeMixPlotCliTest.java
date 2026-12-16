/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class TreeMixPlotCliTest {
    @TempDir Path dir;
    final ByteArrayOutputStream messages = new ByteArrayOutputStream();
    final PrintStream stream = new PrintStream(messages);

    @Test void helpDescribesUpstreamDependencyAndPanels() {
        assertEquals(0, TreeMixPlotCli.run(new String[]{"--help"}, stream, stream));
        assertTrue(messages.toString().contains("RColorBrewer"));
        assertTrue(messages.toString().contains("tree|residuals"));
    }

    @Test void missingFitIsSkippedWithActionAndNoFigure() throws Exception {
        Path out = dir.resolve("skipped");
        assertEquals(3, TreeMixPlotCli.run(new String[]{"--stem", dir.resolve("fit").toString(),
                "--out", out.toString()}, stream, stream));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Restore the TreeMix fit output"));
        assertFalse(Files.exists(out.resolve("tree.pdf")));
    }

    @Test void invalidPanelFailsBeforeCheckingRuntime() throws Exception {
        Path out = dir.resolve("failed");
        assertEquals(2, TreeMixPlotCli.run(new String[]{"--stem", "absent", "--panel", "other",
                "--out", out.toString()}, stream, stream));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Use --panel"));
    }

    @Test void refusesWrongUpstreamFileBeforeRunningIt() throws Exception {
        Path out = dir.resolve("unavailable");
        Path stem = dir.resolve("fit");
        for (String ext : new String[]{".covse.gz", ".vertices.gz", ".edges.gz"})
            Files.writeString(Path.of(stem + ext), "test");
        Path script = Files.writeString(dir.resolve("other.R"), "stop('unexpected')");
        assertEquals(3, TreeMixPlotCli.run(new String[]{"--stem", stem.toString(), "--panel", "tree",
                "--plot-script", script.toString(), "--out", out.toString()}, stream, stream));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(TreeMixPlotCli.SOURCE_SHA256));
        assertFalse(Files.exists(out.resolve("plot.log")));
    }
}
