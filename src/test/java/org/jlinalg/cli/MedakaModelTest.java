/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.net.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.api.parallel.Isolated;
import static org.junit.jupiter.api.Assertions.*;

/** Offline argument and file checks only. No model or analysis runtime is required. */
@Isolated("Deny network requests during local input checks")
class MedakaModelTest {
    private static final String NAME = "r941_min_sup_g507_model.tar.gz";
    @TempDir Path root;

    private static String call(int expected, String... args) {
        var original = ProxySelector.getDefault();
        var bytes = new ByteArrayOutputStream();
        try (var console = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            ProxySelector.setDefault(new ProxySelector() {
                @Override public List<Proxy> select(URI uri) {
                    throw new AssertionError("Unexpected network request during offline check");
                }
                @Override public void connectFailed(URI uri, SocketAddress address, IOException error) {
                    throw new AssertionError(error);
                }
            });
            assertEquals(expected, MedakaModel.run(args, console, console), bytes::toString);
        } finally {
            ProxySelector.setDefault(original);
        }
        return bytes.toString(StandardCharsets.UTF_8);
    }

    private void reject(String label, int code, String... options) throws IOException {
        var out = root.resolve(label);
        var args = new ArrayList<>(List.of("--out", out.toString()));
        args.addAll(List.of(options));
        String log = call(code, args.toArray(String[]::new));
        String marker = code == 3 ? "SKIP3" : "FAIL2";
        assertTrue(log.contains(marker), log);
        for (String file : List.of("model.tsv", "models", NAME, "work"))
            assertFalse(Files.exists(out.resolve(file)), file);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker), log);
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + code), status);
        assertTrue(status.contains(code == 3 ? "\"skipped\"" : "\"failed\""), status);
    }

    @Test void helpMarksScopeAndVerificationMode() {
        String help = call(0, "--help");
        for (String term : List.of("P054", "longread_umi", "--verify-only", "--installed", "--archive", "--download"))
            assertTrue(help.contains(term), help);
    }

    @Test void requireOneSourceAndExplicitDownload() throws IOException {
        reject("none", 2);
        reject("conflict", 2, "--installed", root.resolve("missing").toString(),
                "--archive", root.resolve(NAME).toString());
        reject("disabled", 2, "--download", "false");
        reject("invalid", 2, "--download", "yes");
        reject("invalid-verify", 2, "--archive", root.resolve(NAME).toString(), "--verify-only", "1");
    }

    @Test void absentFilesAndDirectoriesSkipWithoutFallback() throws IOException {
        Path dir = root.resolve("installed");
        reject("missing-archive", 3, "--archive", root.resolve(NAME).toString());
        reject("missing-dir", 3, "--installed", dir.toString());
        Files.createDirectory(dir);
        reject("missing-file", 3, "--installed", dir.toString(), "--verify-only", "true");
    }

    @Test void rejectWrongFileTypesAndLinksWhereSupported() throws IOException {
        var dir = Files.createDirectory(root.resolve("installed"));
        var folder = Files.createDirectory(dir.resolve(NAME));
        reject("archive-dir", 2, "--archive", folder.toString());
        reject("installed-dir", 2, "--installed", dir.toString());
        var target = Files.writeString(root.resolve("ordinary-file"), "invalid");
        reject("file-as-dir", 2, "--installed", target.toString());
        var other = Files.createDirectory(root.resolve("other"));
        var link = other.resolve(NAME);
        try {
            Files.createSymbolicLink(link, target);
        } catch (FileSystemException | UnsupportedOperationException unsupported) {
            // Windows can require a separate privilege to create a symbolic link.
            return;
        }
        reject("archive-link", 2, "--archive", link.toString());
        reject("installed-link", 2, "--installed", other.toString(), "--verify-only", "true");
        assertTrue(Files.isSymbolicLink(link));
        assertEquals("invalid", Files.readString(target));
    }

    @Test void matchingNameAndSizeCannotQualifyInvalidBytes() throws IOException {
        var dir = Files.createDirectory(root.resolve("installed"));
        var file = Files.writeString(dir.resolve(NAME), "short");
        reject("truncated", 2, "--archive", file.toString());
        byte[] wrong = new byte[1_859_510];
        Files.write(file, wrong);
        reject("wrong-archive", 2, "--archive", file.toString(), "--verify-only", "true");
        reject("wrong-install", 2, "--installed", dir.toString(), "--verify-only", "false");
        assertArrayEquals(wrong, Files.readAllBytes(file));
    }

    @Test void occupiedOutputKeepsPreviousReceiptAndModel() throws IOException {
        Path out = root.resolve("prior");
        Path models = Files.createDirectories(out.resolve("models"));
        Path receipt = Files.writeString(out.resolve("model.tsv"), "preserve receipt");
        Path model = Files.writeString(models.resolve(NAME), "preserve model");
        call(2, "--archive", root.resolve("absent").toString(), "--out", out.toString());
        assertEquals("preserve receipt", Files.readString(receipt));
        assertEquals("preserve model", Files.readString(model));
        assertFalse(Files.exists(out.resolve("WARNINGS.md")));
        assertFalse(Files.exists(out.resolve("analysis-status.json")));
    }
}
