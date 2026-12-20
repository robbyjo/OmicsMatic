/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Strictness;
import com.google.gson.stream.JsonReader;
import com.google.gson.stream.JsonToken;
import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.io.InputStreamReader;
import java.net.URI;
import java.net.URLDecoder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Read the Isabl analyses endpoint without retaining arbitrary results or application settings. */
final class IsablAnalyses {
    private IsablAnalyses() {}

    record Page(long count, String next, List<Analysis> results) {}
    record Analysis(long pk, String application, String version, String status, List<Target> targets,
                    List<Long> referenceIds, List<Long> dependencies, Map<String, String> results) {}
    record Target(long pk, String systemId, String individual, List<String> projects) {}
    private enum Source { LIVE, EXPORT, BUNDLE }

    // isabl_cli 2.0.2, options.ANALYSIS_STATUS. INVALID is a CLI diagnostic, not a persisted state.
    private static final Set<String> STATUSES = Set.of("CREATED", "FAILED", "FINISHED", "IN_PROGRESS",
            "STAGED", "STARTED", "SUBMITTED", "SUCCEEDED", "REJECTED");
    private static final Set<String> FILES = Set.of("reads", "metrics", "vartrix", "hscn");

    static List<Analysis> read(Path export) throws IOException {
        try (var input = Files.newInputStream(export)) {
            return parse(input, true).results();
        } catch (Invalid e) {
            throw e;
        } catch (IOException e) {
            throw new IOException("Cannot read Isabl export. Check file access and select a readable JSON file.");
        }
    }

    /** Individual API pages may be part of a larger result set. The caller checks coverage across requests. */
    static Page page(byte[] payload) throws IOException {
        return parse(new ByteArrayInputStream(payload), false);
    }

    private static Page parse(InputStream input, boolean export) throws IOException {
        try (var in = new JsonReader(new InputStreamReader(input, StandardCharsets.UTF_8.newDecoder()))) {
            in.setStrictness(Strictness.STRICT);
            var ids = new HashSet<Long>();
            Page page;
            if (export && in.peek() == JsonToken.BEGIN_ARRAY) {
                var rows = rows(in, ids);
                page = new Page(rows.size(), null, rows);
            } else {
                page = envelope(in, ids, export ? Source.EXPORT : Source.LIVE);
            }
            if (in.peek() != JsonToken.END_DOCUMENT) throw new Invalid("Expected one JSON document.");
            if (export && (page.next() != null || page.count() != page.results().size()))
                throw new Invalid("Incomplete export. Supply all pages in a pages array.");
            return page;
        } catch (Invalid e) {
            throw e;
        } catch (IOException | IllegalArgumentException | IllegalStateException e) {
            // Reader messages can include arbitrary property names, raw values or credentials.
            throw new Invalid("Check UTF-8 encoding and strict JSON syntax and field types.");
        }
    }

    private static Page envelope(JsonReader in, Set<Long> ids, Source source) throws IOException {
        boolean expectPrevious = !ids.isEmpty();
        long count = -1;
        String next = null;
        List<Analysis> rows = null;
        var names = new HashSet<String>();
        in.beginObject();
        while (in.hasNext()) {
            switch (key(in, names)) {
                case "pages" -> {
                    if (source != Source.EXPORT || names.size() != 1) throw new Invalid("Expected a single pages array.");
                    var page = bundle(in, ids);
                    if (in.hasNext()) throw new Invalid("Do not mix a pages array with other fields.");
                    in.endObject();
                    return page;
                }
                case "count" -> count = number(in, true);
                case "next" -> next = takeNull(in) ? null : link(in);
                case "previous" -> {
                    boolean present = !takeNull(in);
                    if (source != Source.LIVE && present != expectPrevious)
                        throw new Invalid("The previous page link disagrees with the export order.");
                    if (present) link(in);
                }
                case "results" -> rows = rows(in, ids);
                default -> discard(in, 0);
            }
        }
        in.endObject();
        if (count < 0 || rows == null || !names.contains("next"))
            throw new Invalid("Each page must contain count, next and results.");
        if (count < rows.size() || count > 0 && rows.isEmpty() || next != null && count == rows.size())
            throw new Invalid("The page count, continuation and results disagree.");
        return new Page(count, next, rows);
    }

    private static Page bundle(JsonReader in, Set<Long> ids) throws IOException {
        var rows = new ArrayList<Analysis>();
        var links = new HashSet<String>();
        long count = -1;
        in.beginArray();
        while (in.hasNext()) {
            Page page = envelope(in, ids, Source.BUNDLE);
            if (count < 0) count = page.count();
            rows.addAll(page.results());
            boolean more = page.next() != null;
            if (count != page.count() || rows.size() > count || more != in.hasNext()
                    || more != (rows.size() < count) || more && !links.add(page.next()))
                throw new Invalid("Incomplete or repeated pages. Export all pages in order with a stable count.");
            if (more) checkPosition(page.next(), links.size() + 1, rows.size());
        }
        in.endArray();
        if (count < 0) throw new Invalid("Supply at least one page, even for zero results.");
        return new Page(count, null, List.copyOf(rows));
    }

    /** Offline links are never followed. Check explicit positions when the server supplied them. */
    private static void checkPosition(String next, int page, int offset) throws Invalid {
        String query = URI.create(next).getRawQuery();
        if (query == null) return;
        boolean found = false;
        for (String field : query.split("&")) {
            String[] pair = field.split("=", 2);
            String key = URLDecoder.decode(pair[0], StandardCharsets.UTF_8);
            if (!key.equals("page") && !key.equals("offset")) continue;
            String expected = Integer.toString(key.equals("page") ? page : offset);
            if (found || pair.length < 2 || !expected.equals(URLDecoder.decode(pair[1], StandardCharsets.UTF_8)))
                throw new Invalid("Page number or offset disagrees with the export order.");
            found = true;
        }
    }

    private static List<Analysis> rows(JsonReader in, Set<Long> ids) throws IOException {
        var rows = new ArrayList<Analysis>();
        in.beginArray();
        while (in.hasNext()) {
            Analysis row = analysis(in);
            if (!ids.add(row.pk())) throw new Invalid("Duplicate analysis primary key.");
            rows.add(row);
        }
        in.endArray();
        return List.copyOf(rows);
    }

    private static Analysis analysis(JsonReader in) throws IOException {
        long pk = 0;
        String name = "", version = "", status = "";
        List<Target> targets = List.of();
        List<Long> references = List.of(), dependencies = List.of();
        Map<String, String> results = Map.of();
        var names = new HashSet<String>();
        in.beginObject();
        while (in.hasNext()) {
            switch (key(in, names)) {
                case "pk" -> pk = number(in, false);
                case "status" -> status = text(in);
                case "application" -> {
                    var fields = new HashSet<String>();
                    in.beginObject();
                    while (in.hasNext()) {
                        switch (key(in, fields)) {
                            case "pk" -> number(in, false);
                            case "name" -> name = text(in);
                            case "version" -> version = optional(in);
                            default -> discard(in, 0);
                        }
                    }
                    in.endObject();
                }
                case "targets" -> targets = targets(in);
                case "references" -> references = links(in);
                case "analyses" -> dependencies = links(in);
                case "dependencies" -> throw new Invalid("Use the Isabl analyses field for dependency links.");
                case "results" -> results = results(in);
                default -> discard(in, 0);
            }
        }
        in.endObject();
        if (pk == 0 || name.isBlank() || !STATUSES.contains(status))
            throw new Invalid("Each analysis requires a positive pk, application.name and valid status.");
        if (dependencies.contains(pk)) throw new Invalid("An analysis cannot depend on itself.");
        return new Analysis(pk, name, version, status, targets, references, dependencies, results);
    }

    private static List<Target> targets(JsonReader in) throws IOException {
        var rows = new ArrayList<Target>();
        var ids = new HashSet<Long>();
        in.beginArray();
        while (in.hasNext()) {
            long pk = 0;
            String systemId = "", individual = "";
            List<String> projects = List.of();
            var names = new HashSet<String>();
            in.beginObject();
            while (in.hasNext()) {
                switch (key(in, names)) {
                    case "pk" -> pk = number(in, false);
                    case "system_id" -> systemId = optional(in);
                    case "sample" -> individual = nested(in, "individual", "identifier");
                    case "projects" -> projects = projects(in);
                    default -> discard(in, 0);
                }
            }
            in.endObject();
            if (pk == 0 || !ids.add(pk)) throw new Invalid("Missing or duplicate target pk.");
            rows.add(new Target(pk, systemId, individual, projects));
        }
        in.endArray();
        return List.copyOf(rows);
    }

    private static String nested(JsonReader in, String field, String leaf) throws IOException {
        if (takeNull(in)) return "";
        String value = "";
        var names = new HashSet<String>();
        in.beginObject();
        while (in.hasNext()) {
            String key = key(in, names);
            if (field.equals(key)) value = leaf == null ? optional(in) : nested(in, leaf, null);
            else if ("pk".equals(key)) number(in, false);
            else discard(in, 0);
        }
        in.endObject();
        return value;
    }

    private static List<String> projects(JsonReader in) throws IOException {
        var titles = new ArrayList<String>();
        var ids = new HashSet<Long>();
        in.beginArray();
        while (in.hasNext()) {
            var names = new HashSet<String>();
            in.beginObject();
            while (in.hasNext()) {
                switch (key(in, names)) {
                    case "pk" -> {
                        if (!ids.add(number(in, false))) throw new Invalid("Duplicate project pk.");
                    }
                    case "title" -> {
                        String title = optional(in);
                        if (!title.isEmpty()) titles.add(title);
                    }
                    default -> discard(in, 0);
                }
            }
            in.endObject();
        }
        in.endArray();
        return List.copyOf(titles);
    }

    // The full analysis serializer and compact results serializer expose IDs and nested records respectively.
    private static List<Long> links(JsonReader in) throws IOException {
        var ids = new LinkedHashSet<Long>();
        in.beginArray();
        while (in.hasNext()) {
            long id = 0;
            if (in.peek() == JsonToken.NUMBER) {
                id = number(in, false);
            } else {
                var names = new HashSet<String>();
                in.beginObject();
                while (in.hasNext()) {
                    if ("pk".equals(key(in, names))) id = number(in, false);
                    else discard(in, 0);
                }
                in.endObject();
            }
            if (id == 0 || !ids.add(id)) throw new Invalid("Missing or duplicate linked primary key.");
        }
        in.endArray();
        return List.copyOf(ids);
    }

    private static Map<String, String> results(JsonReader in) throws IOException {
        if (takeNull(in)) return Map.of();
        var files = new LinkedHashMap<String, String>();
        var names = new HashSet<String>();
        in.beginObject();
        while (in.hasNext()) {
            String key = key(in, names);
            if (!FILES.contains(key)) {
                discard(in, 0);
            } else if (!takeNull(in)) {
                String path = text(in);
                String authority = path.contains("://") || path.startsWith("//") ? URI.create(path).getRawAuthority() : null;
                if (path.isBlank() || path.contains("?") || path.contains("#") || authority != null && authority.contains("@"))
                    throw new Invalid("Supply plain result file paths without credentials, queries or fragments.");
                files.put(key, path);
            }
        }
        in.endObject();
        return Map.copyOf(files);
    }

    private static String link(JsonReader in) throws IOException {
        String value = text(in);
        URI uri = URI.create(value);
        if (value.isBlank() || uri.getRawUserInfo() != null || uri.getFragment() != null || uri.isOpaque()
                || uri.isAbsolute() && (!Set.of("http", "https").contains(uri.getScheme()) || uri.getHost() == null))
            throw new Invalid("Invalid pagination URL.");
        return value;
    }

    private static long number(JsonReader in, boolean zeroAllowed) throws IOException {
        if (in.peek() == JsonToken.NUMBER) {
            String value = in.nextString();
            if (zeroAllowed && "0".equals(value)) return 0;
            if (value.matches("[1-9][0-9]{0,18}")) return Long.parseLong(value);
        }
        throw new Invalid("Use positive integer primary keys and a nonnegative integer count.");
    }

    private static boolean takeNull(JsonReader in) throws IOException {
        if (in.peek() != JsonToken.NULL) return false;
        in.nextNull();
        return true;
    }

    private static String optional(JsonReader in) throws IOException {
        return takeNull(in) ? "" : text(in);
    }

    private static String text(JsonReader in) throws IOException {
        if (in.peek() != JsonToken.STRING) throw new Invalid("Expected a string field.");
        String value = in.nextString();
        if (value.codePoints().anyMatch(c -> Character.isISOControl(c) || c == 0x2028 || c == 0x2029
                || Character.getType(c) == Character.SURROGATE))
            throw new Invalid("Invalid character in an identifier, file path or URL.");
        return value;
    }

    private static String key(JsonReader in, Set<String> names) throws IOException {
        String name = in.nextName();
        if (name.codePoints().anyMatch(Character::isISOControl)) throw new Invalid("Control character in a JSON key.");
        if (!names.add(name)) throw new Invalid("Duplicate JSON property.");
        return name;
    }

    /** Check duplicate keys even in ignored metadata. Never retain the values. */
    private static void discard(JsonReader in, int depth) throws IOException {
        if (depth > 128) throw new Invalid("JSON is nested too deeply.");
        switch (in.peek()) {
            case BEGIN_OBJECT -> {
                var names = new HashSet<String>();
                in.beginObject();
                while (in.hasNext()) {
                    key(in, names);
                    discard(in, depth + 1);
                }
                in.endObject();
            }
            case BEGIN_ARRAY -> {
                in.beginArray();
                while (in.hasNext()) discard(in, depth + 1);
                in.endArray();
            }
            default -> in.skipValue();
        }
    }

    private static final class Invalid extends IOException {
        private static final long serialVersionUID = 1L;

        Invalid(String message) {
            super("Invalid Isabl analysis data. " + message);
        }
    }
}
