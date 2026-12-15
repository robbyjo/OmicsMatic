/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import com.sun.net.httpserver.HttpExchange;
import com.sun.net.httpserver.HttpServer;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.net.InetSocketAddress;
import java.net.URI;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HexFormat;
import java.util.List;
import java.util.Map;
import java.util.concurrent.CopyOnWriteArrayList;
import java.util.zip.ZipEntry;
import java.util.zip.ZipOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TopmedOriginalTest {
    @TempDir Path tmp;
    private static final String JOB = "job-20251016-102620-166";
    private static final String KEY = "fixture-handle-distinct-from-checksum";
    private static final String REPORT = "statistics/lift-over.txt";

    private static String metadata(int state, String name, String size) {
        return """
                {"id":"%s","state":%d,"outputParams":[{"name":"output","files":[
                {"name":"%s","size":"%s","hash":"%s"}]}]}
                """.formatted(JOB, state, name, size, KEY);
    }

    private static String sha(byte[] data) throws Exception {
        return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data));
    }

    private Map<String,String> saved(String json, String selected, byte[] data) throws IOException {
        Path meta = Files.writeString(tmp.resolve("job.json"), json);
        Path source = Files.write(tmp.resolve("payload.data"), data);
        return new HashMap<>(Map.of("job-id", JOB, "file", selected, "metadata", meta.toString(), "result-file", source.toString()));
    }

    @Test void offlinePreservesZippedReturnedBytesAndOpaqueHandle() throws Exception {
        var buffer = new ByteArrayOutputStream();
        try (var zip = new ZipOutputStream(buffer)) {
            zip.putNextEntry(new ZipEntry("test-output.txt"));
            zip.write("test output only".getBytes(StandardCharsets.UTF_8));
        }
        byte[] content = buffer.toByteArray();
        var opts = saved(metadata(8, "chr_20.zip", "314 MB"), "chr_20.zip", content);
        opts.put("sha256", sha(content));
        var manifest = new HashMap<String,Object>();
        var warnings = new ArrayList<String>();
        TopmedOriginal.run(opts, tmp, manifest, warnings);
        assertArrayEquals(content, Files.readAllBytes(tmp.resolve("files/chr_20.zip")));
        assertEquals(content.length, ((Number)manifest.get("result_bytes")).intValue());
        assertEquals(sha(content), manifest.get("result_sha256"));
        assertEquals(true, manifest.get("independent_sha256_matched"));
        assertFalse(manifest.toString().contains(KEY));
        assertTrue(warnings.isEmpty());
    }

    @Test void liveProtocolGetsOneListedFileAndCarriesOnlyTestHeader() throws Exception {
        var requests = new CopyOnWriteArrayList<String>();
        byte[] result = "synthetic interval report\n".getBytes(StandardCharsets.UTF_8);
        HttpServer server = HttpServer.create(new InetSocketAddress("127.0.0.1", 0), 0);
        server.createContext("/", e -> {
            requests.add(e.getRequestMethod() + " " + e.getRequestURI().getPath() + " " + e.getRequestHeaders().getFirst("X-Auth-Token"));
            if (e.getRequestURI().getPath().startsWith("/api/"))
                respond(e, 200, metadata(4, REPORT, result.length + " bytes").getBytes(StandardCharsets.UTF_8));
            else respond(e, 200, result);
        });
        server.start();
        try {
            var manifest = new HashMap<String,Object>();
            var warnings = new ArrayList<String>();
            var opts = Map.of("job-id", JOB, "file", REPORT);
            TopmedOriginal.fetch(opts, tmp, manifest, warnings, origin(server), "artificial");
            assertEquals(List.of("GET /api/v2/jobs/" + JOB + " artificial", "GET /share/results/" + KEY + "/" + REPORT + " artificial"), requests);
            assertArrayEquals(result, Files.readAllBytes(tmp.resolve("files").resolve(REPORT)));
            assertEquals(sha(result), manifest.get("result_sha256"));
            assertEquals(1, warnings.size());
        } finally { server.stop(0); }
    }

    @Test void unauthorizedNotFoundAndCrossOriginRedirectSkipWithoutDisclosure() throws Exception {
        for (int status : new int[]{401, 403, 404, 410, 429, 503, 302}) {
            var server = HttpServer.create(new InetSocketAddress("127.0.0.1", 0), 0);
            server.createContext("/", e -> {
                if (status == 302) e.getResponseHeaders().set("Location", "https://example.invalid/private");
                respond(e, status, new byte[0]);
            });
            server.start();
            try {
                var ex = assertThrows(VariantScoreAnalysis.Unavailable.class, () -> TopmedOriginal.fetch(
                        Map.of("job-id", JOB, "file", REPORT), tmp, new HashMap<>(), new ArrayList<>(), origin(server), "artificial"));
                assertFalse(ex.getMessage().contains("artificial"));
            } finally { server.stop(0); }
        }
    }

    @Test void terminalStatesAreDistinctFromWaitingMissingAndRetired() throws Exception {
        for (int state : new int[]{1, 2, 3, 7, 10, -1, 5, 6, 9}) {
            var opts = saved(metadata(state, REPORT, "1 byte"), REPORT, new byte[]{1});
            var ex = assertThrows(IOException.class, () -> TopmedOriginal.run(opts, tmp, new HashMap<>(), new ArrayList<>()));
            assertEquals(state == 1 || state == 2 || state == 3 || state == 7 || state == 10, ex instanceof VariantScoreAnalysis.Unavailable);
        }
        var missing = saved(metadata(4, REPORT, "1 byte"), "absent.txt", new byte[]{1});
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> TopmedOriginal.run(missing, tmp, new HashMap<>(), new ArrayList<>()));
    }

    @Test void failedDigestAndLengthLeaveNoPublishedArtifact() throws Exception {
        var opts = saved(metadata(4, REPORT, "2 bytes"), REPORT, new byte[]{1});
        opts.put("sha256", sha(new byte[]{1}));
        assertTrue(assertThrows(IOException.class, () -> TopmedOriginal.run(opts, tmp, new HashMap<>(), new ArrayList<>())).getMessage().contains("length"));
        Files.writeString(Path.of(opts.get("metadata")), metadata(4, REPORT, "1 byte"));
        opts.put("sha256", "0".repeat(64));
        assertTrue(assertThrows(IOException.class, () -> TopmedOriginal.run(opts, tmp, new HashMap<>(), new ArrayList<>())).getMessage().contains("SHA-256"));
        try (var files = Files.list(tmp.resolve("files/statistics"))) { assertEquals(0, files.count()); }
    }

    @Test void disabledWithoutExplicitAuthenticationAndRejectsUnsafeNamesOrAmbiguity() throws Exception {
        assertThrows(VariantScoreAnalysis.Unavailable.class, () -> TopmedOriginal.run(Map.of("job-id", JOB, "file", REPORT), tmp, new HashMap<>(), new ArrayList<>()));
        for (String name : List.of("../escape", "/absolute", "a\\b", "C:escape", "NUL", "a//b")) {
            assertThrows(IOException.class, () -> TopmedOriginal.run(Map.of("job-id", JOB, "file", name), tmp, new HashMap<>(), new ArrayList<>()));
        }
        var opts = saved(metadata(4, REPORT, "1 byte").replace(JOB, JOB + "-wrong"), REPORT, new byte[]{1});
        assertTrue(assertThrows(IOException.class, () -> TopmedOriginal.run(opts, tmp, new HashMap<>(), new ArrayList<>())).getMessage().contains("job ID"));
        opts.put("token-env", "UNUSED");
        assertTrue(assertThrows(IOException.class, () -> TopmedOriginal.run(opts, tmp, new HashMap<>(), new ArrayList<>())).getMessage().contains("both"));
    }

    private static URI origin(HttpServer server) { return URI.create("http://127.0.0.1:" + server.getAddress().getPort()); }

    private static void respond(HttpExchange e, int status, byte[] body) throws IOException {
        try (e) {
            e.sendResponseHeaders(status, body.length == 0 ? -1 : body.length);
            if (body.length > 0) e.getResponseBody().write(body);
        }
    }
}
