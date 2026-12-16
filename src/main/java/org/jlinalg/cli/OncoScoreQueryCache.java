/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Instant;
import java.util.HashMap;
import java.util.Map;

/** Retains verified timestamped PubMed responses with the corresponding counts. */
final class OncoScoreQueryCache implements AutoCloseable {
    record Metadata(String retrieved, String sha) {}
    record Observation(Metadata metadata, OncoScorePubmed.Result result) {}
    private final Path prior, responses;
    private final Map<String,Metadata> available = new HashMap<>();
    private final Map<String,Observation> used = new HashMap<>();
    private final VariantScoreAnalysis.TableWriter index;
    private final OncoScorePubmed.Source network;
    private final boolean offline;
    private String serviceError;

    OncoScoreQueryCache(Path work, Path prior, boolean offline, OncoScorePubmed.Source network) throws IOException {
        this.prior = prior;
        this.offline = offline;
        this.network = network;
        if (prior != null) {
            try (var input = Files.newBufferedReader(prior.resolve("responses.tsv"))) {
                if (!"key\tretrieved_utc\tsha256".equals(input.readLine()))
                    throw new IOException("Expected key, retrieved_utc and sha256 in responses.tsv");
                String line;
                while ((line = input.readLine()) != null) {
                    String[] row = line.split("\t", -1);
                    if (row.length != 3 || !row[0].matches("[0-9a-f]{64}") || !row[2].matches("[0-9a-f]{64}"))
                        throw new IOException("Malformed entry in responses.tsv");
                    Instant.parse(row[1]);
                    if (available.putIfAbsent(row[0], new Metadata(row[1], row[2])) != null)
                        throw new IOException("Duplicate search key in responses.tsv: " + row[0]);
                }
            }
        }
        responses = Files.createDirectory(work.resolve("responses"));
        index = VariantScoreAnalysis.output(work, "responses.tsv", "key", "retrieved_utc", "sha256");
    }

    Observation obtain(String term) throws IOException, InterruptedException {
        String key = OncoScorePubmed.key(term);
        if (used.containsKey(key)) return used.get(key);
        Metadata m = available.get(key);
        byte[] data;
        OncoScorePubmed.Result result;
        if (m != null) {
            data = Files.readAllBytes(prior.resolve("responses").resolve(key + ".xml"));
            if (!m.sha().equals(OncoScorePubmed.sha(data))) throw new IOException("Response checksum mismatch for " + key);
            result = OncoScorePubmed.parse(data);
        } else {
            if (offline || serviceError != null) return null;
            try {
                data = network.fetch(term);
                result = OncoScorePubmed.parse(data);
            } catch (IOException ex) {
                serviceError = ex.getMessage() == null ? ex.getClass().getSimpleName() : ex.getMessage();
                return null;
            }
            m = new Metadata(Instant.now().toString(), OncoScorePubmed.sha(data));
        }
        Files.write(responses.resolve(key + ".xml"), data);
        index.printRecord(key, m.retrieved(), m.sha());
        var observation = new Observation(m, result);
        used.put(key, observation);
        return observation;
    }

    String serviceError() { return serviceError; }
    int size() { return used.size(); }
    @Override public void close() throws IOException { index.close(); }
}
