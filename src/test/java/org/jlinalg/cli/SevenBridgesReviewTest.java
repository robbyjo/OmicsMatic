/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SevenBridgesReviewTest {
    @TempDir Path root;
    private static final String DIGEST = "0123456789abcdef".repeat(4);
    private static final List<String> REVIEWS = List.of("review", "rheo-review");
    private static final Map<String,String> STARTS = Map.of("start", "start-task", "rheo-run", "start-automation");

    private void refusal(int expected, String action, boolean endpoint, String... options) throws IOException {
        Path dir = Files.createTempDirectory(root, action);
        Path input = Files.writeString(dir.resolve("request.json"), "{}");
        Path dest = dir.resolve("result");
        var args = new ArrayList<>(List.of("sb-task", action, "--input", input.toString(),
                "--out", dest.toString(), "--no-log", "--no-config"));
        if (endpoint) args.addAll(List.of("--test-port", "8443", "--test-ca", dir.resolve("missing.pem").toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var console = new PrintStream(bytes)) {
            assertEquals(expected, JLinAlgCli.run(args.toArray(String[]::new), console, console), bytes::toString);
        }
        String marker = expected == 3 ? "SKIP3" : "FAIL2";
        assertTrue(bytes.toString().contains(marker));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        String status = Files.readString(dest.resolve("analysis-status.json"));
        assertTrue(status.contains("\"exit_code\":" + expected), status);
        assertTrue(status.contains(expected == 3 ? "\"skipped\"" : "\"failed\""), status);
        try (var files = Files.list(dest)) {
            assertTrue(files.noneMatch(p -> p.getFileName().toString().endsWith(".tsv")));
        }
        for (String file : List.of("task.py", "rheo.py", "reply.tmp"))
            assertFalse(Files.exists(dest.resolve(file)), file);
    }

    @Test void helpListsBothReviewCommandsAndDigest() {
        var bytes = new ByteArrayOutputStream();
        try (var console = new PrintStream(bytes)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"sb-task", "--help", "--no-log", "--no-config"}, console, console));
        }
        assertTrue(bytes.toString().matches("(?s).*(?<![-\\w])review(?![-\\w]).*"));
        assertTrue(bytes.toString().contains("rheo-review"));
        assertTrue(bytes.toString().contains("--reviewed-sha256"));
    }

    @Test void reviewsRequireEndpointAndTestCertificate() throws IOException {
        for (String action : REVIEWS) {
            refusal(2, action, false);
            refusal(3, action, true);
        }
    }

    @Test void reviewsAreReadOnly() throws IOException {
        for (String action : REVIEWS) {
            for (String permission : List.of("create-draft", "start-task", "start-automation"))
                refusal(2, action, true, "--allow", permission);
            refusal(2, action, true, "--reviewed-sha256", DIGEST);
        }
    }

    @Test void digestIsOnlyForStartingReviewedWork() throws IOException {
        for (String action : List.of("status", "rheo-check", "rheo-status", "rheo-state"))
            refusal(2, action, true, "--reviewed-sha256", DIGEST);
        refusal(2, "draft", true, "--allow", "create-draft", "--reviewed-sha256", DIGEST);
    }

    @Test void digestDoesNotReplacePermission() throws IOException {
        for (var start : STARTS.entrySet()) {
            refusal(2, start.getKey(), true, "--reviewed-sha256", DIGEST);
            refusal(2, start.getKey(), true, "--allow", "create-draft", "--reviewed-sha256", DIGEST);
            refusal(3, start.getKey(), true, "--allow", start.getValue(), "--reviewed-sha256", DIGEST);
        }
    }

    @Test void malformedDigestFailsBeforeCertificateCheck() throws IOException {
        for (var start : STARTS.entrySet())
            for (String digest : List.of(DIGEST.substring(1), DIGEST + "0", DIGEST.toUpperCase(Locale.ROOT),
                    "g" + DIGEST.substring(1)))
                refusal(2, start.getKey(), true, "--allow", start.getValue(), "--reviewed-sha256", digest);
    }
}
