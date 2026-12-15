/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ZcallOriginalTest {
    @TempDir Path dir;

    @Test void missingInputCreatesActionableSkip() throws IOException {
        Path out = dir.resolve("result");
        var messages = new ByteArrayOutputStream();
        try (var output = new PrintStream(messages)) {
            assertEquals(3, ZcallOriginal.run(new String[]{"--out", out.toString()}, output, output));
        }
        assertTrue(messages.toString().contains("Supply --bpm"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("zcall.ped")));
    }

    @Test void verifiesReadbackAndRejectsCorruptOutput() throws IOException {
        Files.writeString(dir.resolve("zcall.map"), "1 rs1 0 1\n1 rs2 0 2\n");
        Files.writeString(dir.resolve("zcall.fam"), "A A -9 -9 1 -9\n");
        Files.writeString(dir.resolve("zcall.ped"), "A A -9 -9 1 -9 A G 0 0\n");
        Files.writeString(dir.resolve("zcall_log.json"), """
                {"total_samples":1,"total_snps":2,"total_calls":2,"zcall_attempts":1,"zcall_gains":0}
                """);
        var manifest = new LinkedHashMap<String,Object>();
        ZcallOriginal.verifyOutput(dir, List.of("A"), manifest);
        assertEquals(4, ((Map<?,?>)manifest.get("output_sha256")).size());
        assertEquals(2L, manifest.get("total_calls"));
        assertThrows(IOException.class, () -> ZcallOriginal.verifyOutput(dir, List.of("B"), manifest));
        Files.writeString(dir.resolve("zcall.ped"), "A A -9 -9 1 -9 A G\n");
        assertThrows(IOException.class, () -> ZcallOriginal.verifyOutput(dir, List.of("A"), manifest));
    }

    @Test void missingPublishedOutputsAreFailures() {
        IOException error = assertThrows(IOException.class,
                () -> ZcallOriginal.verifyOutput(dir, List.of("A"), new LinkedHashMap<>()));
        assertTrue(error.getMessage().contains("Incomplete Sanger output"));
        assertFalse(error instanceof java.nio.file.NoSuchFileException);
    }
}
