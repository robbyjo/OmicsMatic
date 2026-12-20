/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import com.sun.net.httpserver.HttpServer;
import java.io.IOException;
import java.net.InetSocketAddress;
import java.nio.charset.StandardCharsets;
import java.util.List;
import java.util.Queue;
import java.util.concurrent.ConcurrentLinkedQueue;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;

class IsablApiTest {
    private static final String FILTERS = "application__name=MONDRIAN-QC&targets__projects__title=P+%2B+%26+DLP"
            + "&targets__sample__individual__identifier=I%2F1&status__in=SUCCEEDED%2CFINISHED";
    private static final String PATH = "/api/v1/analyses?";
    private static final String TOKEN = "test-only";
    private static final String PRIVATE = "/restricted/private-data";
    private record Reply(int status, String body) {}
    private record Request(String method, String resource, String authorization, String accept) {}

    private final Queue<Reply> replies = new ConcurrentLinkedQueue<>();
    private final Queue<Request> received = new ConcurrentLinkedQueue<>();
    private HttpServer server;
    private String root;

    @BeforeEach void start() throws Exception {
        server = HttpServer.create(new InetSocketAddress("127.0.0.1", 0), 0);
        root = "http://127.0.0.1:" + server.getAddress().getPort() + "/api/v1/";
        server.createContext("/", exchange -> {
            try (exchange) {
                var headers = exchange.getRequestHeaders();
                received.add(new Request(exchange.getRequestMethod(), exchange.getRequestURI().toString(),
                        headers.getFirst("Authorization"), headers.getFirst("Accept")));
                Reply reply = replies.poll();
                if (reply == null) reply = new Reply(500, "unexpected request");
                if (reply.status() == 302) exchange.getResponseHeaders().add("Location", PRIVATE);
                exchange.getResponseHeaders().add("Content-Type", "application/json");
                exchange.sendResponseHeaders(reply.status(), 0);
                if (reply.body() == null) {
                    byte[] chunk = new byte[64 * 1024];
                    for (int i = 0; i < 129; i++) exchange.getResponseBody().write(chunk);
                } else {
                    exchange.getResponseBody().write(reply.body().getBytes(StandardCharsets.UTF_8));
                }
            }
        });
        server.start();
    }

    @AfterEach void stop() {
        if (server != null) server.stop(0);
    }

    private static String row(int id, String status) {
        return "{\"pk\":" + id + ",\"application\":{\"name\":\"MONDRIAN-QC\"},\"status\":\"" + status + "\"}";
    }

    private void page(int count, String next, String... rows) {
        String link = next == null ? "null" : "\"" + next + "\"";
        replies.add(new Reply(200, "{\"count\":" + count + ",\"next\":" + link + ",\"results\":["
                + String.join(",", rows) + "]}"));
    }

    private static List<IsablAnalyses.Analysis> fetch(String root, String token) throws Exception {
        return IsablApi.fetch(root, token, "MONDRIAN-QC", "P + & DLP", "I/1");
    }

    private IOException reject() {
        IOException error = assertThrows(IOException.class, () -> fetch(root, TOKEN));
        assertFalse(error.getMessage().contains(TOKEN));
        assertFalse(error.getMessage().contains(PRIVATE));
        assertFalse(error.getMessage().contains(root));
        assertFalse(error.getMessage().contains(FILTERS));
        assertNull(error.getCause());
        return error;
    }

    @Test void requestsOnlyDlpListingsAndAcceptsBothCompletedStatuses() throws Exception {
        String first = PATH + FILTERS;
        String second = first + "&limit=1&offset=1";
        page(2, root + "analyses?" + FILTERS + "&limit=1&offset=1", row(7, "SUCCEEDED"));
        page(2, null, row(5, "FINISHED"));
        assertEquals(List.of(7L, 5L), fetch(root, TOKEN).stream().map(IsablAnalyses.Analysis::pk).toList());
        assertEquals(List.of(new Request("GET", first, "Token test-only", "application/json"),
                new Request("GET", second, "Token test-only", "application/json")), List.copyOf(received));
    }

    @Test void acceptsEmptyListingAndRelativePageLinks() throws Exception {
        page(0, null);
        assertTrue(fetch(root, TOKEN).isEmpty());
        page(3, PATH + FILTERS + "&page=2", row(1, "FINISHED"));
        page(3, "?" + FILTERS + "&page=3", row(2, "FINISHED"));
        page(3, null, row(3, "SUCCEEDED"));
        assertEquals(3, fetch(root, TOKEN).size());
        assertEquals(4, received.size());
    }

    @Test void refusesInvalidRootsCredentialsAndFiltersBeforeSending() {
        for (String bad : List.of(root + "extra", root + "?x=" + TOKEN, root + "#frag", root.replace("127.0.0.1", "localhost"),
                root.replace("127.0.0.1", "user@127.0.0.1"), "/api/v1/", "https://user:secret@127.0.0.1/api/v1/",
                "https://127.0.0.1/api/%761/", "https://127.0.0.1:0/api/v1/", "https://127.0.0.1/api/v1/?x=1")) {
            IOException error = assertThrows(IOException.class, () -> fetch(bad, TOKEN));
            assertFalse(error.getMessage().contains("secret"));
            assertFalse(error.getMessage().contains(TOKEN));
            assertNull(error.getCause());
        }
        assertThrows(IOException.class, () -> fetch(root, "private-credential"));
        assertThrows(IsablApi.Unavailable.class, () -> fetch(root, "test-only\r\nInjected: true"));
        assertThrows(IsablApi.Unavailable.class, () -> fetch(root, null));
        assertThrows(IOException.class, () -> IsablApi.fetch(root, TOKEN, "MONDRIAN-QC", "", "I"));
        assertTrue(received.isEmpty());
    }

    @Test void rejectsUnsafeOrNonadvancingLinksBeforeAnotherRequest() {
        String complete = root + "analyses?" + FILTERS + "&offset=1";
        for (String bad : List.of(complete.replace("127.0.0.1", "localhost"),
                complete.replace("http:", "https:"), complete.replace("127.0.0.1", "user@127.0.0.1"),
                complete.replace("/analyses", PRIVATE), complete.replace("/analyses", "/other/../analyses"),
                complete.replace("MONDRIAN-QC", "OTHER"), complete.replace("offset=1", "offset=2"),
                complete.replace("offset=1", "offset=0"), complete.replace("offset=1", "page=1"),
                complete + "#fragment", complete + "&offset=1", complete + "&page=2", complete + "&secret=" + TOKEN,
                complete + "&limit=0", complete + "&%6fffset=1", "?offset=1", "//127.0.0.1" + PATH + FILTERS + "&page=2")) {
            int before = received.size();
            page(2, bad, row(1, "SUCCEEDED"));
            reject();
            assertEquals(before + 1, received.size());
        }
    }

    @Test void rejectsIncompleteDuplicateInconsistentOrUnfilteredResults() {
        String second = PATH + FILTERS + "&offset=1";
        page(2, null, row(1, "SUCCEEDED"));
        reject();
        page(2, second, row(1, "FINISHED"));
        page(2, null, row(1, "FINISHED"));
        reject();
        page(2, second, row(1, "FINISHED"));
        page(3, null, row(2, "FINISHED"), row(3, "SUCCEEDED"));
        reject();
        page(2, second);
        reject();
        page(1, second, row(1, "FINISHED"));
        reject();
        page(1, null, row(1, "FAILED"));
        reject();
        page(1, null, row(1, "SUCCEEDED").replace("MONDRIAN-QC", "OTHER"));
        reject();
        replies.add(new Reply(200, PRIVATE + TOKEN));
        reject();
        assertEquals(10, received.size());
    }

    @Test void protectsCredentialsAndDistinguishesDenialsFromInvalidResponses() {
        for (int status : List.of(401, 403, 429, 503)) {
            replies.add(new Reply(status, PRIVATE + TOKEN));
            IOException error = reject();
            assertInstanceOf(IsablApi.Unavailable.class, error);
            assertTrue(error.getMessage().contains(Integer.toString(status)));
        }
        for (int status : List.of(206, 302, 400)) {
            replies.add(new Reply(status, PRIVATE + TOKEN));
            assertFalse(reject() instanceof IsablApi.Unavailable);
        }
        assertEquals(7, received.size());
        server.stop(0);
        server = null;
        assertInstanceOf(IsablApi.Unavailable.class, reject());
    }

    @Test void rejectsOversizeChunkedResponses() {
        replies.add(new Reply(200, null));
        assertTrue(reject().getMessage().contains("too large"));
        assertEquals(1, received.size());
    }
}
