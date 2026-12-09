/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AracneApOriginalTest {
    @TempDir Path root;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String op, String... args) {
        try (var stream = new PrintStream(messages)) { return AracneApOriginal.run(op, args, stream, stream); }
    }

    @Test void helpDescribesBothOperationsAndPrivateRequirements() {
        assertEquals(0, run("infer-original", "--help"));
        assertEquals(0, run("network-original", "--help"));
        for (String text : new String[]{"--java8", "--jar", "--bootstraps", "--calibration", "pvalue"})
            assertTrue(messages.toString().contains(text));
    }

    @Test void missingLicensedJarYieldsActionableSkipAndNoNetwork() throws Exception {
        Path out = root.resolve("skipped");
        assertEquals(3, run("network-original", "--jar", root.resolve("absent.jar").toString(), "--out", out.toString()));
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warning.contains("SKIP3")); assertTrue(warning.contains("--java8")); assertTrue(warning.contains("SourceForge"));
        assertFalse(Files.exists(out.resolve("network.tsv")));
    }

    @Test void differentEditionCannotExecuteAsValidatedBinary() throws Exception {
        Path jar = Files.writeString(root.resolve("different.jar"), "other bytes");
        Path dest = root.resolve("wrong");
        assertEquals(3, run("infer-original", "--jar", jar.toString(), "--out", dest.toString(), "--no-dpi"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("differs from the verified release"));
    }

    @Test void singleRunRejectsConsolidationOptionsAndDuplicateFlags() {
        assertEquals(2, run("infer-original", "--bootstraps", "2"));
        assertEquals(2, run("infer-original", "--no-bonferroni"));
        assertEquals(2, run("network-original", "--no-dpi", "--no-dpi"));
        assertEquals(2, run("typo-original", "--help"));
    }
}
