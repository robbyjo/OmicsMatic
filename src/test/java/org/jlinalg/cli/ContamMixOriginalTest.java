/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ContamMixOriginalTest {
    @TempDir Path temp;

    @Test void unavailableOriginalRuntimeLeavesActionableSkip() throws Exception {
        Path out = temp.resolve("skip");
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(3, ContamMixCli.run(new String[]{"original", "--mn", "input.mn",
                    "--runtime", temp.toString(), "--out", out.toString()}, stream, stream));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_runtime.sh"));
        assertFalse(Files.exists(out.resolve("summary.tsv")));
    }

    @Test void countStageOptionsOnPrecomputedCountsFailBeforeRuntimeLookup() throws Exception {
        Path out = temp.resolve("invalid");
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            assertEquals(2, ContamMixCli.run(new String[]{"original", "--mn", "input.mn",
                    "--trim-bases", "5", "--out", out.toString()}, stream, stream));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("apply only to --bam"));
        assertFalse(Files.exists(out.resolve("summary.tsv")));
    }

    @Test void resourceAndHelpAreAvailableWithoutExternalPrograms() throws Exception {
        var buffer = new ByteArrayOutputStream();
        try (var stream = new PrintStream(buffer);
             var driver = ContamMixOriginal.class.getResourceAsStream("/org/jlinalg/cli/contammix-original.R")) {
            assertEquals(0, ContamMixCli.run(new String[]{"original", "--help"}, stream, stream));
            assertTrue(buffer.toString().contains("mitochondrial consensus"));
            assertNotNull(driver);
        }
    }
}
