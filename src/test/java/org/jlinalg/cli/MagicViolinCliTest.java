/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MagicViolinCliTest {
    @TempDir Path dir;

    private int run(String output) {
        return MagicCli.run(new String[]{"violin", "--imputed", dir.resolve("x.tsv").toString(),
                "--metadata", dir.resolve("m.tsv").toString(), "--gene", "A", "--group", "batch",
                "--out", dir.resolve(output).toString()}, System.out, System.err);
    }

    @Test void groupsByCellKeyAndPlotsReportedQuantiles() throws IOException {
        Files.writeString(dir.resolve("x.tsv"), "cell\tA\tB\na\t0\t1\nb\t-2\t1\nc\t2\t1\nd\t4\t1\n");
        Files.writeString(dir.resolve("m.tsv"), "cell\tbatch\nd\tone\nc\ttwo\nb\ttwo\na\tone\n");
        assertEquals(0, run("valid"));
        var lines = Files.readAllLines(dir.resolve("valid/summary.tsv"));
        assertEquals("one\tA\t2\t1\t0.0\t1.0\t2.0\t3.0\t4.0", lines.get(1));
        assertEquals("two\tA\t2\t0\t-2.0\t-1.0\t0.0\t1.0\t2.0", lines.get(2));
        assertEquals("a\tone\tA\t0.0", Files.readAllLines(dir.resolve("valid/distribution.tsv")).get(1));
        var plot = ImageIO.read(dir.resolve("valid/violin.png").toFile());
        assertTrue(plot.getWidth() >= 760);
        assertEquals(560, plot.getHeight());
    }

    @Test void reportsUnavailableOrInvalidAnnotations() throws IOException {
        Files.writeString(dir.resolve("x.tsv"), "cell\tA\na\t1\nb\t2\n");
        assertEquals(3, run("missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        Files.writeString(dir.resolve("m.tsv"), "cell\tbatch\na\tone\na\ttwo\n");
        assertEquals(2, run("duplicate"));
        assertTrue(Files.readString(dir.resolve("duplicate/WARNINGS.md")).contains("Duplicated cell"));
        assertFalse(Files.exists(dir.resolve("duplicate/violin.png")));
        Files.writeString(dir.resolve("m.tsv"), "cell\tbatch\na\tone\nc\ttwo\n");
        assertEquals(2, run("mismatch"));
        assertFalse(Files.exists(dir.resolve("mismatch/distribution.tsv")));
    }
}
