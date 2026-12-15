/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class OmeCorrectionCliTest {
    @TempDir Path dir;

    private int run(String... args) {
        var sink = new PrintStream(new ByteArrayOutputStream());
        return OmeCorrectionCli.run(args, sink, sink);
    }

    @Test void missingImageLeavesAnActionableSkipAndNoPartialImage() throws Exception {
        Path out = dir.resolve("result");
        assertEquals(3, run("r046", "--input", dir.resolve("absent.ome.tif").toString(), "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Restore"));
        assertFalse(Files.exists(out.resolve("corrected.ome.tif")));
    }

    @Test void missingInterpreterLeavesNoPartialResult() throws Exception {
        var input = Files.write(dir.resolve("input.ome.tif"), new byte[]{73, 73});
        var out = dir.resolve("no-python");
        assertEquals(3, run("r046", "--input", input.toString(), "--python", dir.resolve("absent-python").toString(),
                "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("executable"));
        assertFalse(Files.exists(out.resolve("summary.json")));
    }

    @Test void rejectsAmbiguousMetadataConventionBeforeStartingAnyWorker() throws Exception {
        var input = Files.write(dir.resolve("input.ome.tif"), new byte[]{73, 73});
        var out = dir.resolve("bad");
        assertEquals(2, run("r046", "--input", input.toString(), "--channel-metadata", "guess", "--out", out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("published or named"));
        assertFalse(Files.exists(out.resolve("corrected.ome.tif")));
    }
}
