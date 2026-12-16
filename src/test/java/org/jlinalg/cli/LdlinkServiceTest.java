/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import com.google.gson.JsonArray;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import com.sun.net.httpserver.HttpServer;
import java.io.PrintStream;
import java.net.InetSocketAddress;
import java.net.URI;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.concurrent.atomic.AtomicReference;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class LdlinkServiceTest {
    private static final String TOKEN = "fixtureToken731";
    @TempDir Path temp;
    private HttpServer server;
    private URI origin;
    private int status = 200;
    private String response = "";
    private final AtomicInteger requests = new AtomicInteger();
    private final AtomicReference<JsonObject> posted = new AtomicReference<>();
    private final AtomicReference<String> resource = new AtomicReference<>();

    @BeforeEach void start() throws Exception {
        server = HttpServer.create(new InetSocketAddress("127.0.0.1", 0), 0);
        origin = URI.create("http://127.0.0.1:" + server.getAddress().getPort() + "/LDlinkRest/");
        server.createContext("/", exchange -> {
            requests.incrementAndGet();
            resource.set(exchange.getRequestMethod() + " " + exchange.getRequestURI());
            try (exchange) {
                String body = new String(exchange.getRequestBody().readAllBytes(), StandardCharsets.UTF_8);
                posted.set(JsonParser.parseString(body).getAsJsonObject());
                if (status == 302) exchange.getResponseHeaders().add("Location", origin.resolve("redirected").toString());
                byte[] bytes = response.getBytes(StandardCharsets.UTF_8);
                exchange.sendResponseHeaders(status, bytes.length);
                exchange.getResponseBody().write(bytes);
            }
        });
        server.start();
    }

    @AfterEach void stop() {
        if (server != null) server.stop(0);
    }

    private String fixture(String name) throws Exception {
        try (var in = getClass().getResourceAsStream("/org/jlinalg/cli/ldlink/" + name)) {
            assertNotNull(in);
            return new String(in.readAllBytes(), StandardCharsets.UTF_8);
        }
    }

    private int run(String mode, String data, String token, String label, String... extras) throws Exception {
        Path input = temp.resolve(label + ".txt");
        Files.writeString(input, data);
        var args = new ArrayList<>(List.of(mode, mode.equals("pair-service") ? "--pairs" : "--variants", input.toString(),
                "--pop", "CEU,GBR", "--genome-build", "grch37", "--out", temp.resolve(label).toString()));
        args.addAll(List.of(extras));
        try (var sink = new PrintStream(java.io.OutputStream.nullOutputStream())) {
            return LdlinkService.runAt(args.toArray(String[]::new), sink, sink, origin, token);
        }
    }

    private void noSecret(String label) throws Exception {
        try (var files = Files.walk(temp.resolve(label))) {
            for (Path f : files.filter(Files::isRegularFile).toList())
                assertFalse(Files.readString(f).contains(TOKEN), f.toString());
        }
    }

    @Test void pairJsonMatchesTheOriginalOutputBytes() throws Exception {
        response = fixture("pair.json");
        assertEquals(0, run("pair-service", "rs2\trs1\n", TOKEN, "pair"));
        assertEquals("POST /LDlinkRest/ldpair?token=" + TOKEN, resource.get());
        assertEquals("CEU+GBR", posted.get().get("pop").getAsString());
        assertEquals("grch37", posted.get().get("genome_build").getAsString());
        assertTrue(posted.get().get("json_out").getAsBoolean());
        assertEquals("[[\"rs2\",\"rs1\"]]", posted.get().get("snp_pairs").toString());
        assertEquals(response, Files.readString(temp.resolve("pair/pairs.json")));
        assertEquals(posted.get(), JsonParser.parseString(Files.readString(temp.resolve("pair/request.json"))));
        noSecret("pair");
    }

    @Test void originalMatrixRetainsPhysicalOrderAndNumericFormatting() throws Exception {
        response = fixture("matrix.tsv");
        assertEquals(0, run("matrix-service", "rs2\nrs1\n", TOKEN, "matrix", "--measure", "d"));
        assertEquals("POST /LDlinkRest/ldmatrix?token=" + TOKEN, resource.get());
        assertEquals("rs2\nrs1", posted.get().get("snps").getAsString());
        assertEquals("d", posted.get().get("r2_d").getAsString());
        assertEquals(response, Files.readString(temp.resolve("matrix/matrix.tsv")));
        noSecret("matrix");
    }

    @Test void keepsPerPairErrorsAndMissingMatrixCellsVisible() throws Exception {
        JsonArray pairs = JsonParser.parseString(fixture("pair.json")).getAsJsonArray();
        pairs.add(JsonParser.parseString("{\"pair\":[\"rs3\",\"rs4\"],\"error\":\"Reference variant unavailable\"}"));
        response = pairs.toString();
        assertEquals(0, run("pair-service", "rs2\trs1\nrs3\trs4\n", TOKEN, "partial"));
        assertTrue(Files.readString(temp.resolve("partial/WARNINGS.md")).contains("Reference variant unavailable"));
        assertEquals(response, Files.readString(temp.resolve("partial/pairs.json")));
        response = "RS_number\trs1\trs2\nrs1\t1.0\tNA\nrs2\tNA\tNA\n";
        assertEquals(0, run("matrix-service", "rs1\nrs2\nrs3\n", TOKEN, "missing"));
        String warning = Files.readString(temp.resolve("missing/WARNINGS.md"));
        assertTrue(warning.contains("2 of 3"));
        assertTrue(warning.contains("undefined LD"));
    }

    @Test void skipsUnavailableOrQuotaLimitedServiceWithoutFollowingRedirects() throws Exception {
        assertEquals(3, run("pair-service", "rs2\trs1\n", "", "no-token"));
        assertEquals(0, requests.get());
        assertTrue(Files.readString(temp.resolve("no-token/WARNINGS.md")).contains("LDLINK_TOKEN"));
        status = 302;
        assertEquals(3, run("pair-service", "rs2\trs1\n", TOKEN, "redirect"));
        assertEquals(1, requests.get());
        status = 429;
        assertEquals(3, run("pair-service", "rs2\trs1\n", TOKEN, "quota"));
        assertEquals(2, requests.get());
        assertFalse(Files.exists(temp.resolve("quota/pairs.json")));
        status = 200; response = "{\"error\":\"Invalid access token\"}";
        assertEquals(3, run("pair-service", "rs2\trs1\n", TOKEN, "denied"));
        noSecret("denied");
    }

    @Test void rejectsTruncationWrongPairsAndEchoedCredentials() throws Exception {
        response = "RS_number\trs1\trs2\nrs1\t1\t0.5\n";
        assertEquals(2, run("matrix-service", "rs1\nrs2\n", TOKEN, "truncated"));
        assertFalse(Files.exists(temp.resolve("truncated/matrix.tsv")));
        response = fixture("pair.json");
        assertEquals(2, run("pair-service", "rs1\trs2\n", TOKEN, "wrong-pair"));
        assertFalse(Files.exists(temp.resolve("wrong-pair/pairs.json")));
        response = "{\"error\":\"wrong token " + TOKEN + "\"}";
        assertEquals(2, run("pair-service", "rs2\trs1\n", TOKEN, "echo"));
        noSecret("echo");
    }

    @Test void rejectsInvalidInputsBeforeNetworkUse() throws Exception {
        assertEquals(2, run("matrix-service", "rs1\nrs1\n", TOKEN, "duplicate"));
        assertEquals(2, run("pair-service", "rs2\trs1\textra\n", TOKEN, "extra"));
        assertEquals(2, run("pair-service", "rs2\trs1\n".repeat(11), TOKEN, "too-many"));
        assertEquals(0, requests.get());
    }
}
