/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Readv2OriginalTest {
    @TempDir Path dir;
    final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    int run(String... opts) {
        try (var stream = new PrintStream(messages)) {
            return Readv2Original.run(opts, stream, stream);
        }
    }

    @Test void sourceAndLicenseMatchUpstreamAndVersionDistinguishesTag() throws Exception {
        String base = "/org/jlinalg/omics/readv2/";
        for (var item : Map.of("READ2.py", Readv2Original.SOURCE_SHA, "LICENSE",
                "230184f60bae2feaf244f10a8bac053c8ff33a183bcc365b4d8b876d2b7f4809").entrySet()) {
            try (var stream = Readv2Original.class.getResourceAsStream(base + item.getKey())) {
                assertNotNull(stream);
                assertEquals(item.getValue(), HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(stream.readAllBytes())));
            }
        }
        assertEquals(0, run("--version"));
        assertTrue(messages.toString().contains("2.1.1 (READ2.py v2.01)"));
        assertEquals(0, run("-h"));
        assertTrue(messages.toString().contains("--2pow"));
    }

    @Test void detectsInvalidScientificSettingsBeforeInputOrRuntime() throws Exception {
        Path out = dir.resolve("invalid");
        assertEquals(2, run("--out", out.toString(), "--bfile", "absent", "--norm-method", "value", "--2pow"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("positive --norm-value"));
        assertFalse(Files.exists(out.resolve("Read_Results.tsv")));
        assertEquals(2, run("--out", dir.resolve("dup").toString(), "--window-est", "--window-est", "false"));
        assertTrue(messages.toString().contains("Duplicate option"));
    }

    @Test void missingPanelIdentifiesExactMissingFile() throws Exception {
        Path out = dir.resolve("missing");
        String prefix = dir.resolve("samples").toString();
        Files.writeString(Path.of(prefix + ".bed"), "bed");
        assertEquals(3, run("--out", out.toString(), "--bfile", prefix));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(prefix + ".bim"));
    }

    @Test void missingLauncherAndIncompatibleInterpreterPreserveNeighbors() throws Exception {
        String prefix = dir.resolve("measured panel").toString();
        for (String ext : List.of(".bed", ".bim", ".fam")) Files.writeString(Path.of(prefix + ext), ext);
        Path neighbor = Files.writeString(Path.of(prefix + "_test.untouched"), "original");
        Path missing = dir.resolve("missing-python");
        assertEquals(3, run("--out", missing.toString(), "--bfile", prefix, "--python", dir.resolve("absent").toString(),
                "--window-est", "--2pow", "true", "--norm-value", ".25", "--window-size", "50000000"));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("private Unix-like Python environment"));
        Path java = Path.of(System.getProperty("java.home"), "bin", System.getProperty("os.name").startsWith("Windows") ? "java.exe" : "java");
        Path failed = dir.resolve("missing-imports");
        assertEquals(3, run("--out", failed.toString(), "--bfile", prefix, "--python", java.toString()));
        assertTrue(Files.size(failed.resolve("runtime.log")) > 0);
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("plinkio==0.9.8"));
        assertFalse(Files.exists(failed.resolve("private")));
        assertEquals("original", Files.readString(neighbor));
        assertEquals(".bed", Files.readString(Path.of(prefix + ".bed")));
    }
}
