/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class NfcoreContainerSetupTest {
    @TempDir Path temporary;

    @Test void exportedKitHasEveryCompletePinnedOriginalInputAndWarnings() throws Exception {
        Path out = temporary.toRealPath().resolve("new-kit");
        var messages = new ByteArrayOutputStream();
        try (var stream = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            assertEquals(0, NfcoreContainerSetupCli.run(new String[]{"--export-setup", out.toString()}, stream, stream));
        }
        Map<?, ?> marker = (Map<?, ?>) SimpleJson.parse(Files.readString(out.resolve("EXPORT-COMPLETED.json")));
        assertEquals("COMPLETE_EXACT_NFCORE_CONTAINER_SETUP_EXPORT", marker.get("status"));
        assertEquals(Boolean.FALSE, marker.get("runtime_installed"));
        Map<?, ?> files = (Map<?, ?>) marker.get("files");
        assertEquals(java.util.Set.of("prepare_runtime.py", "LOCK.json", "REPOSITORY-SNAPSHOT.json.gz", "runtime-inventory.json"), files.keySet());
        for (var entry : files.entrySet()) {
            byte[] raw = Files.readAllBytes(out.resolve(entry.getKey().toString())); Map<?, ?> expected = (Map<?, ?>) entry.getValue();
            assertEquals(((Number) expected.get("bytes")).longValue(), raw.length);
            assertEquals(expected.get("sha256"), java.util.HexFormat.of().formatHex(java.security.MessageDigest.getInstance("SHA-256").digest(raw)));
        }
        assertEquals(350, ((Map<?, ?>) SimpleJson.parse(Files.readString(out.resolve("runtime-inventory.json")))).size());
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("SKIP3/exit3")); assertTrue(warnings.contains("FAIL2/exit2")); assertTrue(warnings.contains("Never enable WSL"));
        assertFalse(Files.exists(out.resolve("runtime")));
    }

    @Test void existingDestinationIsRefusedWithoutChangingOrAddingFiles() throws Exception {
        Path out = Files.createDirectory(temporary.resolve("existing")).toRealPath();
        Path original = out.resolve("keep.txt"); Files.writeString(original, "unique original bytes");
        try (var stream = new PrintStream(new ByteArrayOutputStream(), true, StandardCharsets.UTF_8)) {
            assertEquals(2, NfcoreContainerSetupCli.run(new String[]{"--export-setup", out.toString()}, stream, stream));
        }
        assertEquals("unique original bytes", Files.readString(original));
        try (var files = Files.list(out)) { assertEquals(1, files.count()); }
    }
}
