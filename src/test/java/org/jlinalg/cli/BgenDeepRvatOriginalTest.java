/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BgenDeepRvatOriginalTest {
    @TempDir Path temp;

    private int call(String... args) {
        try (var out = new PrintStream(new ByteArrayOutputStream())) {
            return BgenDeepRvatOriginal.run(args, out, out);
        }
    }

    @Test void helpDescribesTheActualInputSet() {
        assertEquals(0, call("--help"));
        assertTrue(BgenDeepRvatOriginal.HELP.contains("x.zarr"));
        assertTrue(BgenDeepRvatOriginal.HELP.contains("--repeat"));
    }

    @Test void missingBurdenSkipsWithoutPublishingPartialOutput() throws Exception {
        Path result = temp.resolve("missing");
        assertEquals(3, call("--burdens", temp.resolve("absent.zarr").toString(), "--out", result.toString()));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("Restore --burdens"));
        assertFalse(Files.exists(result.resolve("pseudovariants.bgen")));
    }

    @Test void invalidRepeatFailsWithActionableWarning() throws Exception {
        Path result = temp.resolve("bad");
        assertEquals(2, call("--repeat", "last-two", "--out", result.toString()));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("integer repeat"));
        assertFalse(Files.exists(result.resolve("pseudovariants.sample")));
    }
}
