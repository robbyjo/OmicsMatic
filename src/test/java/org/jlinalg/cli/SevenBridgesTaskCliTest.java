/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SevenBridgesTaskCliTest {
    @TempDir Path root;
    private final ByteArrayOutputStream bytes = new ByteArrayOutputStream();
    private final PrintStream output = new PrintStream(bytes);

    private Path refusal(int code, String action, String... extra) throws IOException {
        var dir = Files.createTempDirectory(root, "check");
        Path input = Files.writeString(dir.resolve("request.json"), "{\"name\":\"sensitive-test-value\"}");
        Path dest = dir.resolve("result");
        var args = new ArrayList<>(List.of("sb-task", action, "--input", input.toString(),
                "--out", dest.toString(), "--no-log", "--no-config"));
        args.addAll(List.of(extra));
        bytes.reset();
        assertEquals(code, JLinAlgCli.run(args.toArray(String[]::new), output, output), bytes::toString);
        String marker = code == 3 ? "SKIP3" : "FAIL2";
        assertTrue(bytes.toString().contains(marker));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        assertFalse(Files.exists(dest.resolve("task.tsv")));
        assertFalse(Files.exists(dest.resolve("task.py")));
        assertFalse(Files.exists(dest.resolve("reply.tmp")));
        try (var paths = Files.list(dest)) {
            for (Path p : paths.toList()) assertFalse(Files.readString(p).contains("sensitive-test-value"));
        }
        return dest;
    }

    @Test void marksWritesAndStatusSeparately() {
        assertEquals(0, JLinAlgCli.run(new String[]{"sb-task","--help","--no-log","--no-config"}, output, output));
        for (String phrase : List.of("create-draft", "start-task", "status", "SB_AUTH_TOKEN", "charges", "SKIP3"))
            assertTrue(bytes.toString().contains(phrase));
    }

    @Test void requiresAuthorizationForEachWrite() throws IOException {
        refusal(2, "draft", "--live","eu");
        refusal(2, "draft", "--live","eu","--allow","start-task");
        refusal(2, "start", "--live","eu");
        refusal(2, "start", "--live","eu","--allow","create-draft");
        refusal(2, "status", "--live","eu","--allow","start-task");
    }

    @Test void noImplicitDestinationOrArbitraryHost() throws IOException {
        refusal(2, "status");
        refusal(2, "status", "--live","https://example.invalid");
        refusal(2, "status", "--live","eu","--test-port","18000");
        refusal(2, "status", "--test-port","0");
        refusal(2, "status", "--test-port","65536");
        refusal(2, "status", "--test-ca","dummy");
    }

    @Test void skipsBeforeInterpreterOrNetwork() throws IOException {
        refusal(3, "status", "--test-port","8443");
        var ca = Files.writeString(root.resolve("test-ca.pem"), "unused");
        refusal(3, "draft", "--allow","create-draft", "--test-port","8443","--test-ca",ca.toString(),
                "--python",root.resolve("absent").toString());
        refusal(3, "status", "--live","eu","--python",root.resolve("absent").toString());
    }

    @Test void protectsExistingFolder() throws IOException {
        Path dest = refusal(2, "status");
        String original = Files.readString(dest.resolve("WARNINGS.md"));
        assertEquals(2, JLinAlgCli.run(new String[]{"sb-task","start","--out",dest.toString(),
                "--no-log","--no-config"}, output, output));
        assertEquals(original, Files.readString(dest.resolve("WARNINGS.md")));
    }

    @Test void includesPrivateBridge() throws IOException {
        try (InputStream file = SevenBridgesTaskCli.class.getResourceAsStream("/org/jlinalg/sevenbridges/task.py")) {
            assertNotNull(file);
            assertTrue(file.readAllBytes().length > 0);
        }
    }
}
