/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.JsonElement;
import com.google.gson.JsonObject;
import java.io.IOException;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;

/** Read citation pointers and explicitly linked examples, never the contents of external tables. */
final class PubChemTaxonomy {
    private PubChemTaxonomy() {}

    record Source(int number, String name, String id, String url) {}
    record Organism(int number, String taxid, String name, String url) {}
    record Review(boolean hasSection, boolean externalTable, List<Source> sources, List<Organism> organisms) {
        Review {
            sources = List.copyOf(sources);
            organisms = List.copyOf(organisms);
        }
    }

    private static final Pattern ORGANISM = Pattern.compile(
            "https://pubchem\\.ncbi\\.nlm\\.nih\\.gov/taxonomy/([1-9][0-9]*)#section=Natural-Products");

    static Review review(String cid, JsonObject document) throws IOException {
        if (document == null) throw new IOException("Missing PUG View document");
        JsonObject record = object(document.get("Record"), "Record");
        if (!"CID".equals(text(record, "RecordType"))
                || !Integer.toString(number(record, "RecordNumber", 1)).equals(cid))
            throw new IOException("PUG View compound record does not match the requested CID");

        Map<Integer,JsonObject> references = new LinkedHashMap<>();
        for (JsonElement entry : items(record, "Reference")) {
            JsonObject ref = object(entry, "Reference");
            int n = number(ref, "ReferenceNumber", 1);
            if (references.putIfAbsent(n, ref) != null)
                throw new IOException("Duplicate PUG View ReferenceNumber " + n);
        }
        boolean present = false, external = false;
        Map<Integer,Source> sources = new LinkedHashMap<>();
        Map<String,Organism> organisms = new LinkedHashMap<>();
        for (JsonElement entry : items(record, "Section")) {
            JsonObject section = object(entry, "Section");
            switch (text(section, "TOCHeading")) {
                case "Taxonomy" -> {
                    present = true;
                    for (JsonElement item : items(section, "Information")) {
                        JsonObject info = object(item, "Taxonomy Information");
                        Source source = source(info, references);
                        sources.putIfAbsent(source.number(), source);
                        if (info.has("Value")) {
                            JsonObject value = object(info.get("Value"), "Value");
                            if (value.has("ExternalTableName")) {
                                text(value, "ExternalTableName");
                                external = true;
                            }
                        }
                    }
                }
                case "Names and Identifiers" -> {
                    for (JsonElement child : items(section, "Section")) {
                        JsonObject part = object(child, "Section");
                        if (!"Record Description".equals(text(part, "TOCHeading"))) continue;
                        for (JsonElement item : items(part, "Information"))
                            links(object(item, "Record Description Information"), references, organisms);
                    }
                }
            }
        }
        return new Review(present, external, List.copyOf(sources.values()), List.copyOf(organisms.values()));
    }

    private static void links(JsonObject info, Map<Integer,JsonObject> references, Map<String,Organism> found)
            throws IOException {
        if (!info.has("Value")) return;
        JsonObject value = object(info.get("Value"), "Value");
        for (JsonElement annotated : items(value, "StringWithMarkup")) {
            JsonObject field = object(annotated, "StringWithMarkup");
            for (JsonElement entry : items(field, "Markup")) {
                JsonObject link = object(entry, "Markup");
                if (!link.has("URL")) continue;
                String url = text(link, "URL");
                var match = ORGANISM.matcher(url);
                if (!match.matches()) continue;
                int n = source(info, references).number();
                String taxid = match.group(1);
                String description = text(field, "String");
                int start = number(link, "Start", 0), length = number(link, "Length", 1);
                // PUG View offsets count characters from zero. Validate before adding to avoid overflow.
                if (start > description.codePointCount(0, description.length()) - length)
                    throw new IOException("Taxonomy markup lies outside its description");
                int from = description.offsetByCodePoints(0, start);
                String name = description.substring(from, description.offsetByCodePoints(from, length));
                if (name.isBlank() || name.chars().anyMatch(Character::isISOControl))
                    throw new IOException("Invalid organism label in taxonomy markup");
                var organism = new Organism(n, taxid, name, url);
                var previous = found.putIfAbsent(n + ":" + taxid, organism);
                if (previous != null && !previous.equals(organism))
                    throw new IOException("Conflicting organism labels for one taxonomy link and reference");
            }
        }
    }

    private static Source source(JsonObject info, Map<Integer,JsonObject> refs) throws IOException {
        int n = number(info, "ReferenceNumber", 1);
        JsonObject ref = refs.get(n);
        if (ref == null) throw new IOException("Unresolved PUG View ReferenceNumber " + n);
        return new Source(n, text(ref, "SourceName"), ref.has("SourceID") ? text(ref, "SourceID") : "",
                ref.has("URL") ? text(ref, "URL") : "");
    }

    private static JsonObject object(JsonElement value, String key) throws IOException {
        if (value == null || !value.isJsonObject()) throw new IOException("Expected PUG View object " + key);
        return value.getAsJsonObject();
    }

    private static Iterable<JsonElement> items(JsonObject obj, String key) throws IOException {
        if (!obj.has(key)) return List.of();
        JsonElement value = obj.get(key);
        if (!value.isJsonArray()) throw new IOException("Expected PUG View array " + key);
        return value.getAsJsonArray();
    }

    private static String text(JsonObject obj, String key) throws IOException {
        JsonElement value = obj.get(key);
        if (value == null || !value.isJsonPrimitive() || !value.getAsJsonPrimitive().isString()
                || value.getAsString().isBlank()) throw new IOException("Expected nonblank PUG View field " + key);
        return value.getAsString();
    }

    private static int number(JsonObject obj, String key, int min) throws IOException {
        JsonElement value = obj.get(key);
        if (value != null && value.isJsonPrimitive() && value.getAsJsonPrimitive().isNumber()) {
            try {
                int n = Integer.parseInt(value.getAsString());
                if (n >= min) return n;
            } catch (NumberFormatException ignored) {}
        }
        throw new IOException("Expected PUG View integer " + key + " >= " + min);
    }
}
