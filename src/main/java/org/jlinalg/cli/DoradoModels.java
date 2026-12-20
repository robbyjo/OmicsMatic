/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.DirectoryIteratorException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.HexFormat;
import java.util.TreeMap;
import java.util.regex.Pattern;

/** Verify the unpacked SUP and 6mA models selected for Dorado 0.7.2. */
final class DoradoModels {
    static final String BASE = "dna_r10.4.1_e8.2_400bps_sup@v5.0.0";
    static final String MOD = BASE + "_6mA@v1";
    static final String BASE_SHA256 = "7e6fcaefed1d72ed13e604c47720e3eaa9e871dbdb0eeb9f89b1f7e4735f12d0";
    static final String MOD_SHA256 = "672e3880a405cc20bd1540112f488864d0f77213e83806a42cb14e1dbf1cbe2f";

    private static final Pattern NAME = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9._-]*");
    private static final HexFormat HEX = HexFormat.of();

    private DoradoModels() {}

    static void check(Path root) throws IOException {
        requireDirectory(root);
        Path base = root.resolve(BASE);
        Path mod = root.resolve(MOD);
        for (Path dir : new Path[]{base, mod}) {
            requireDirectory(dir);
            requireFile(dir.resolve("config.toml"));
        }
        verify(base, 158, BASE_SHA256);
        verify(mod, 24, MOD_SHA256);
    }

    private static void requireDirectory(Path dir) throws IOException {
        BasicFileAttributes attrs = Files.readAttributes(dir, BasicFileAttributes.class, LinkOption.NOFOLLOW_LINKS);
        if (!attrs.isDirectory() || attrs.isSymbolicLink() || attrs.isOther())
            throw new IOException("Use a real Dorado model directory without links.");
    }

    private static void requireFile(Path file) throws IOException {
        BasicFileAttributes attrs = Files.readAttributes(file, BasicFileAttributes.class, LinkOption.NOFOLLOW_LINKS);
        if (!attrs.isRegularFile() || attrs.isSymbolicLink() || attrs.isOther())
            throw new IOException("Dorado models require regular files. Remove links and nested directories.");
    }

    private static void verify(Path dir, int expectedFiles, String expectedHash) throws IOException {
        try {
            if (!expectedHash.equals(fingerprint(dir, expectedFiles)))
                throw new IOException("Unexpected Dorado model contents. Restore the original " + dir.getFileName() + ".");
        } catch (NoSuchFileException changed) {
            throw new IOException("Dorado model changed during validation. Restore " + dir.getFileName() + ".", changed);
        }
    }

    /** SHA-256 of sorted UTF-8 lines, each a lowercase file SHA-256, two spaces, a filename and LF. */
    static String fingerprint(Path dir) throws IOException {
        return fingerprint(dir, -1);
    }

    private static String fingerprint(Path dir, int expectedFiles) throws IOException {
        requireDirectory(dir);
        var files = new TreeMap<String, Path>();
        try (var entries = Files.newDirectoryStream(dir)) {
            for (Path file : entries) {
                String name = file.getFileName().toString();
                if (!NAME.matcher(name).matches() || files.put(name, file) != null)
                    throw new IOException("Unexpected entry in a Dorado model. Restore the original directory.");
                requireFile(file);
            }
        } catch (DirectoryIteratorException failure) {
            throw failure.getCause();
        }
        if (expectedFiles >= 0 && files.size() != expectedFiles)
            throw new IOException("Expected " + expectedFiles + " files for " + dir.getFileName()
                    + ". Restore the complete, unmodified model.");

        MessageDigest tree = sha256(), content = sha256();
        byte[] buffer = new byte[65536];
        for (var entry : files.entrySet()) {
            try (var in = Files.newInputStream(entry.getValue(), LinkOption.NOFOLLOW_LINKS)) {
                int n;
                while ((n = in.read(buffer)) != -1) content.update(buffer, 0, n);
            }
            String line = HEX.formatHex(content.digest()) + "  " + entry.getKey() + "\n";
            tree.update(line.getBytes(StandardCharsets.UTF_8));
        }
        return HEX.formatHex(tree.digest());
    }

    private static MessageDigest sha256() {
        try {
            return MessageDigest.getInstance("SHA-256");
        } catch (NoSuchAlgorithmException impossible) {
            throw new AssertionError(impossible);
        }
    }
}
