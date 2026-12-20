/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SevenBridgesRheoCliTest {
    @TempDir Path root;
    private static final List<String> READS = List.of("rheo-check", "rheo-status", "rheo-state");
    private static final String PRIVATE_VALUE = "private-rheo-test-value";
    private final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
    private final PrintStream output = new PrintStream(bytes);

    private String refusal(int code, String action, String... extra) throws IOException {
        var dir = Files.createTempDirectory(root, "preflight");
        Path input = Files.writeString(dir.resolve("request.json"), "{\"name\":\"" + PRIVATE_VALUE + "\"}");
        Path dest = dir.resolve("result");
        var args = new ArrayList<>(List.of("sb-task", action, "--input", input.toString(),
                "--out", dest.toString(), "--no-log", "--no-config"));
        args.addAll(List.of(extra));
        bytes.reset();
        assertEquals(code, JLinAlgCli.run(args.toArray(String[]::new), output, output), bytes::toString);
        String marker = code == 3 ? "SKIP3" : "FAIL2";
        String message = bytes.toString();
        assertTrue(message.contains(marker), message);
        assertFalse(message.contains(PRIVATE_VALUE));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        for (String file : List.of("task.tsv", "automation.tsv", "task.py", "rheo.py", "reply.tmp"))
            assertFalse(Files.exists(dest.resolve(file)), file);
        try (var paths = Files.list(dest)) {
            for (Path p : paths.toList()) assertFalse(Files.readString(p).contains(PRIVATE_VALUE));
        }
        return message;
    }

    @Test void describesSeparateAutomationAuthorization() {
        assertEquals(0, JLinAlgCli.run(new String[]{"sb-task","--help","--no-log","--no-config"}, output, output));
        for (String action : READS) assertTrue(bytes.toString().contains(action), action);
        assertTrue(bytes.toString().contains("rheo-run"));
        assertTrue(bytes.toString().contains("start-automation"));
    }

    @Test void requiresExplicitConsentBeforeAnyAutomationRun() throws IOException {
        assertTrue(refusal(2, "rheo-run", "--test-port","8443").contains("start-automation"));
        for (String consent : List.of("create-draft", "start-task", "START-AUTOMATION"))
            refusal(2, "rheo-run", "--test-port","8443", "--allow",consent);
    }

    @Test void readActionsRejectWriteConsent() throws IOException {
        for (String action : READS) {
            refusal(2, action, "--test-port","8443", "--allow","start-automation");
            refusal(2, action, "--test-port","8443", "--allow","start-task");
        }
    }

    @Test void requiresAnExplicitEndpoint() throws IOException {
        for (String action : READS) refusal(2, action);
        refusal(2, "rheo-run", "--allow","start-automation");
        refusal(2, "rheo-check", "--live","https://example.invalid");
    }

    @Test void rejectsMixedEndpointsBeforeCredentials() throws IOException {
        for (String action : READS) refusal(2, action, "--live","eu", "--test-port","8443");
        refusal(2, "rheo-run", "--allow","start-automation", "--live","eu", "--test-port","8443");
    }

    @Test void rejectsInvalidLoopbackPort() throws IOException {
        for (String port : List.of("1023", "65536", "8443/path"))
            refusal(2, "rheo-status", "--test-port",port);
        refusal(2, "rheo-state", "--test-ca","dummy");
    }

    @Test void skipsIfTestCertificateIsMissing() throws IOException {
        for (String action : READS)
            assertTrue(refusal(3, action, "--test-port","8443").contains("--test-ca"));
        refusal(3, "rheo-run", "--allow","start-automation", "--test-port","8443",
                "--test-ca",root.resolve("missing.pem").toString());
    }

    @Test void skipsIfInterpreterIsMissing() throws IOException {
        var ca = Files.writeString(root.resolve("test-ca.pem"), "unused");
        for (String action : READS)
            assertTrue(refusal(3, action, "--test-port","8443", "--test-ca",ca.toString()).contains("--python"));
        refusal(3, "rheo-run", "--allow","start-automation", "--test-port","8443",
                "--test-ca",ca.toString(), "--python",root.resolve("absent").toString());
    }
}
