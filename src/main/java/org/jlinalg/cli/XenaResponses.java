/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.JsonElement;
import com.google.gson.JsonParser;
import java.io.IOException;
import java.io.InputStream;
import java.net.URI;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.time.Duration;
import java.time.Instant;
import java.util.HexFormat;

/** Content-verified raw Xena hub responses keyed by the exact endpoint and query. */
final class XenaResponses {
    interface Source {
        byte[] post(URI endpoint, String query) throws Unavailable, InterruptedException;
    }

    static final class Unavailable extends IOException {
        private static final long serialVersionUID = 1L;
        Unavailable(String message) { super(message); }
    }

    static final class Network implements Source {
        private final HttpClient client = HttpClient.newBuilder()
                .connectTimeout(Duration.ofSeconds(25)).followRedirects(HttpClient.Redirect.NORMAL).build();

        @Override public byte[] post(URI endpoint, String query) throws Unavailable, InterruptedException {
            var request = HttpRequest.newBuilder(endpoint).timeout(Duration.ofSeconds(90))
                    .header("Content-Type", "text/plain; charset=utf-8")
                    .header("Accept", "application/json").header("User-Agent", "OmicsMatic-Xena")
                    .POST(HttpRequest.BodyPublishers.ofString(query)).build();
            try {
                var result = client.send(request, HttpResponse.BodyHandlers.ofInputStream());
                try (InputStream body = result.body()) {
                    if (result.statusCode() != 200)
                        throw new Unavailable("Xena returned HTTP " + result.statusCode() + " at " + endpoint);
                    return body.readAllBytes();
                }
            } catch (IOException e) {
                throw new Unavailable("Unable to retrieve Xena response: " + e.getMessage());
            }
        }
    }

    private record Receipt(String endpoint, String query, String retrievedUtc, String sha256) {}
    private static final Gson JSON = new Gson();
    private final URI endpoint;
    private final Path cache, prior;
    private final boolean offline;
    private final Source source;
    private String metadataQuery;
    private JsonElement previousMetadata;
    private boolean editionChecked;

    XenaResponses(URI endpoint, Path output, Path reuse, boolean offline, Source source) throws IOException {
        this.endpoint = endpoint;
        cache = Files.createDirectory(output.resolve("responses"));
        prior = reuse == null ? null : reuse.resolve("responses");
        if (prior != null && !Files.isDirectory(prior))
            throw new Unavailable("Missing responses directory under --reuse " + reuse);
        this.offline = offline;
        this.source = source;
    }

    JsonElement metadata(String query) throws IOException, InterruptedException {
        metadataQuery = query;
        JsonElement row = get(query);
        previousMetadata = row;
        return row;
    }

    JsonElement get(String query) throws IOException, InterruptedException {
        String url = endpoint.toString();
        String key = digest((url + "\n" + query).getBytes(StandardCharsets.UTF_8));
        String dataName = key + ".json", receiptName = key + ".receipt.json";
        Receipt receipt;
        byte[] bytes;
        if (prior != null && (Files.exists(prior.resolve(receiptName)) || Files.exists(prior.resolve(dataName)))) {
            if (!Files.isRegularFile(prior.resolve(receiptName)) || !Files.isRegularFile(prior.resolve(dataName)))
                throw new IOException("Incomplete archived response pair for " + key);
            receipt = JSON.fromJson(Files.readString(prior.resolve(receiptName)), Receipt.class);
            bytes = Files.readAllBytes(prior.resolve(dataName));
            if (receipt == null || !url.equals(receipt.endpoint()) || !query.equals(receipt.query())
                    || !digest(bytes).equals(receipt.sha256()))
                throw new IOException("Wrong source, query or response checksum for " + key);
            Instant.parse(receipt.retrievedUtc());
        } else {
            if (offline) throw new Unavailable("Offline snapshot is missing request " + key);
            if (previousMetadata != null && !editionChecked) verifyEdition();
            bytes = source.post(endpoint, query);
            if (query.equals(metadataQuery)) editionChecked = true;
            receipt = new Receipt(url, query, Instant.now().toString(), digest(bytes));
        }
        JsonElement parsed = JsonParser.parseString(new String(bytes, StandardCharsets.UTF_8));
        if (parsed == null || !parsed.isJsonArray())
            throw new IOException("Xena returned an invalid array for " + key);
        Files.write(cache.resolve(dataName), bytes);
        Files.writeString(cache.resolve(receiptName), JSON.toJson(receipt) + "\n");
        return parsed;
    }

    private void verifyEdition() throws IOException, InterruptedException {
        byte[] current = source.post(endpoint, metadataQuery);
        JsonElement checked = JsonParser.parseString(new String(current, StandardCharsets.UTF_8));
        if (!previousMetadata.equals(checked))
            throw new IOException("Xena metadata changed since the earlier snapshot. Start a new fetch without --reuse");
        Files.write(cache.resolve("edition-recheck.json"), current);
        var receipt = new Receipt(endpoint.toString(), metadataQuery, Instant.now().toString(), digest(current));
        Files.writeString(cache.resolve("edition-recheck.receipt.json"), JSON.toJson(receipt) + "\n");
        editionChecked = true;
    }

    private static String digest(byte[] data) {
        try {
            return HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(data));
        } catch (NoSuchAlgorithmException e) {
            throw new IllegalStateException(e);
        }
    }
}
