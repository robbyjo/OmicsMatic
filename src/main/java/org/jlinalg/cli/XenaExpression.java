/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import com.google.gson.GsonBuilder;
import com.google.gson.JsonArray;
import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import com.google.gson.JsonParser;
import java.io.BufferedWriter;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;

/** Retrieve numeric Xena features in the requested order, preserving dataset units and missing values. */
final class XenaExpression {
    private static final Gson JSON = new GsonBuilder().disableHtmlEscaping().create();
    private static final int FEATURE_BATCH = 32, SAMPLE_BATCH = 512;
    private final String dataset;
    private final XenaResponses api;

    XenaExpression(String dataset, XenaResponses api) {
        this.dataset = JSON.toJson(dataset);
        this.api = api;
    }

    void fetch(String name, List<String> requestedFeatures, List<String> requestedSamples,
               Path dir, List<String> warnings, Map<String,Object> manifest) throws Exception {
        String metadataQuery = "(query {:select [:name :text :type :status] :from [:dataset] "
                + ":where [:= :name " + dataset + "]})";
        JsonArray result = api.metadata(metadataQuery).getAsJsonArray();
        if (result.isEmpty()) throw new XenaResponses.Unavailable("Dataset not found: " + name);
        if (result.size() != 1) throw new IOException("Ambiguous dataset name " + name);
        JsonObject row = result.get(0).getAsJsonObject();
        if (!name.equals(row.get("name").getAsString())) throw new IOException("Dataset identity changed");
        if (!"loaded".equals(row.get("status").getAsString())) throw new XenaResponses.Unavailable("Dataset is not loaded: " + name);
        if (!"genomicMatrix".equals(row.get("type").getAsString()))
            throw new IOException("Expected a numeric genomicMatrix expression dataset");
        JsonObject metadata = JsonParser.parseString(row.get("text").getAsString()).getAsJsonObject();
        Files.writeString(dir.resolve("metadata.json"), JSON.toJson(metadata) + "\n");
        for (String field : List.of("version", "unit")) {
            if (metadata.has(field) && !metadata.get(field).isJsonNull()) manifest.put(field, metadata.get(field).getAsString());
            else warnings.add("The source metadata does not specify " + field + ". See metadata.json before interpreting values.");
        }
        String join = ":from [:dataset] :join [:field [:= :dataset.id :dataset_id]";
        String samplesQuery = "(map :value (query {:select [:value] " + join + " :code [:= :field.id :field_id]] "
                + ":where [:and [:= :dataset.name " + dataset + "] [:= :field.name \"sampleID\"]]}))";
        String featuresQuery = "(map :name (query {:select [:field.name] " + join + "] :where [:= :dataset.name "
                + dataset + "]}))";
        List<String> samples = select(dir.resolve("samples.tsv"), "sample", requestedSamples, identifiers(samplesQuery), warnings);
        List<String> features = select(dir.resolve("features.tsv"), "feature", requestedFeatures, identifiers(featuresQuery), warnings);
        if (features.contains("sampleID")) throw new IOException("sampleID is the Xena sample identifier column, not expression");
        if (samples.isEmpty() || features.isEmpty())
            throw new XenaResponses.Unavailable("No matching samples or features. Use literal identifiers from this dataset edition.");
        manifest.put("matched_features", features.size());
        manifest.put("matched_samples", samples.size());
        Path incomplete = dir.resolve("expression.partial");
        try {
            long missing = writeMatrix(incomplete, samples, features);
            manifest.put("missing_values", missing);
            if (missing > 0) warnings.add(missing + " source measurements are missing. They are recorded as NA.");
            Files.move(incomplete, dir.resolve("expression.tsv"));
        } finally {
            Files.deleteIfExists(incomplete);
        }
    }

    private List<String> identifiers(String query) throws Exception {
        var names = new LinkedHashSet<String>();
        for (JsonElement element : api.get(query).getAsJsonArray()) {
            if (!element.isJsonPrimitive() || !element.getAsJsonPrimitive().isString())
                throw new IOException("Invalid identifier in Xena inventory");
            String id = element.getAsString();
            validateId(id);
            if (!names.add(id)) throw new IOException("Duplicate identifier in Xena inventory: " + id);
        }
        return List.copyOf(names);
    }

    static void validateId(String id) throws IOException {
        if (id.isBlank() || id.chars().anyMatch(Character::isISOControl))
            throw new IOException("Blank or control character in Xena identifier");
    }

    private static List<String> select(Path report, String label, List<String> requested, List<String> available,
                                       List<String> warnings) throws IOException {
        var inventory = new HashSet<>(available);
        var matched = new ArrayList<String>();
        var ids = requested == null ? available : requested;
        try (var output = Files.newBufferedWriter(report)) {
            output.write(label + "\tstatus\n");
            for (String id : ids) {
                boolean present = inventory.contains(id);
                output.write(id + "\t" + (present ? "matched" : "absent") + "\n");
                if (present) matched.add(id);
            }
        }
        if (matched.size() != ids.size())
            warnings.add((ids.size() - matched.size()) + " requested " + label + " identifiers are absent. See " + report.getFileName() + ".");
        return matched;
    }

    private static String vector(List<String> values) {
        return "[" + String.join(" ", values.stream().map(JSON::toJson).toList()) + "]";
    }

    private long writeMatrix(Path file, List<String> samples, List<String> features) throws Exception {
        long missing = 0;
        try (BufferedWriter out = Files.newBufferedWriter(file)) {
            out.write("feature\t" + String.join("\t", samples) + "\n");
            for (int i = 0; i < features.size(); i += FEATURE_BATCH) {
                var batch = features.subList(i, Math.min(i + FEATURE_BATCH, features.size()));
                var lines = batch.stream().map(StringBuilder::new).toList();
                for (int j = 0; j < samples.size(); j += SAMPLE_BATCH) {
                    var block = samples.subList(j, Math.min(j + SAMPLE_BATCH, samples.size()));
                    String query = "(fetch [{:table " + dataset + " :columns " + vector(batch)
                            + " :samples " + vector(block) + "}])";
                    JsonArray data = api.get(query).getAsJsonArray();
                    if (data.size() != batch.size()) throw new IOException("Xena returned the wrong number of feature rows");
                    for (int k = 0; k < data.size(); k++) {
                        JsonArray row = data.get(k).getAsJsonArray();
                        if (row.size() != block.size()) throw new IOException("Xena returned the wrong number of specimen values");
                        for (JsonElement element : row) {
                            String cell = numeric(element);
                            if (cell.equals("NA")) missing++;
                            lines.get(k).append('\t').append(cell);
                        }
                    }
                }
                for (StringBuilder line : lines) { out.write(line.toString()); out.write('\n'); }
            }
        }
        return missing;
    }

    private static String numeric(JsonElement element) throws IOException {
        if (element.isJsonNull()) return "NA";
        if (!element.isJsonPrimitive()) throw new IOException("Non-numeric Xena measurement");
        String value = element.getAsString();
        if (value.equals("NaN")) return "NA";
        if (!element.getAsJsonPrimitive().isNumber() || !Double.isFinite(element.getAsDouble()))
            throw new IOException("Unexpected Xena measurement " + value);
        return value;
    }
}
