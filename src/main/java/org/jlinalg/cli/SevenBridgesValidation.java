/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.MessageDigest;
import java.util.*;
import java.util.regex.Pattern;

/** Checks local RHEO exports. No client or connection is created and no resolved values are emitted. */
final class SevenBridgesValidation {
    private SevenBridgesValidation() {}

    private static final Pattern FILE_ID = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9._-]*");
    private static final Set<String> PRIVATE_KEYS = Set.of("sbauthtoken", "authtoken", "xsbgauthtoken",
            "authorization", "token", "secretsettings", "password", "accesstoken", "apikey");
    private static final Set<String> CHECK = Set.of("automation", "package", "version", "inputs");
    private static final Set<String> RUN = Set.of("automation", "package", "version", "inputs", "name");
    private static final Set<String> WITH_LIMIT = Set.of("automation", "package", "version", "inputs",
            "name", "memory_limit");

    private static void require(boolean valid, String message) {
        if (!valid) throw new IllegalArgumentException(message);
    }

    private static Map<?,?> object(Object value, String message) {
        if (value instanceof Map<?,?> map) return map;
        throw new IllegalArgumentException(message);
    }

    private static boolean matches(Object value, Pattern pattern) {
        return value instanceof String text && pattern.matcher(text).matches();
    }

    private static Map<?,?> read(Map<String,String> opts, String key, Map<String,Object> manifest) throws Exception {
        Path file = SevenBridgesTaskCli.readable(opts, key);
        byte[] bytes;
        if (key.equals("input")) {
            try (var stream = Files.newInputStream(file)) {
                bytes = stream.readNBytes(SevenBridgesTaskCli.MAX_REQUEST_BYTES + 1);
            }
            require(bytes.length <= SevenBridgesTaskCli.MAX_REQUEST_BYTES,
                    "Use a request of at most 2 MiB, as required by the API adapter.");
        } else {
            bytes = Files.readAllBytes(file);
        }
        manifest.put(key + "_sha256", HexFormat.of().formatHex(MessageDigest.getInstance("SHA-256").digest(bytes)));
        try {
            String text = StandardCharsets.UTF_8.newDecoder().decode(ByteBuffer.wrap(bytes)).toString();
            return object(SimpleJson.parse(text), "Expected a JSON object");
        } catch (IOException | IllegalArgumentException ex) {
            throw new IllegalArgumentException("Check --" + key
                    + " for one UTF-8 JSON object with unique keys, finite numbers and signed 64-bit integers.");
        }
    }

    private static void checkInputs(Object value) {
        if (value instanceof Map<?,?> map) {
            if ("File".equals(map.get("class")) || "Folder".equals(map.get("class")))
                require(matches(map.get("path"), FILE_ID), "Use platform IDs in File or Folder paths.");
            for (var entry : map.entrySet()) {
                String key = entry.getKey().toString().toLowerCase(Locale.ROOT).replaceAll("[^a-z0-9]", "");
                require(!PRIVATE_KEYS.contains(key), "Remove credentials and private settings from request inputs.");
                checkInputs(entry.getValue());
            }
        } else if (value instanceof List<?> list) {
            list.forEach(SevenBridgesValidation::checkInputs);
        }
    }

    private static Map<?,?> request(Map<?,?> doc) {
        require(CHECK.equals(doc.keySet()) || RUN.equals(doc.keySet()) || WITH_LIMIT.equals(doc.keySet()),
                "Supply automation, package, version and inputs. Only a run also has name and optional memory_limit.");
        require(matches(doc.get("automation"), SevenBridgesRheo.ID)
                        && matches(doc.get("package"), SevenBridgesRheo.ID)
                        && matches(doc.get("version"), SevenBridgesRheo.VERSION),
                "Check the canonical lowercase automation and package UUIDs and version.");
        if (doc.containsKey("name"))
            require(doc.get("name") instanceof String text && !text.isBlank()
                            && text.codePoints().allMatch(SevenBridgesValidation::printable),
                    "Supply a nonblank printable run name.");
        if (doc.containsKey("memory_limit"))
            require(doc.get("memory_limit") instanceof Long limit && limit >= 1 && limit <= 4000,
                    "Supply an integer memory_limit from 1 to 4000 MB or omit it.");
        var inputs = object(doc.get("inputs"), "Supply inputs as a JSON object, even when empty.");
        checkInputs(inputs);
        return inputs;
    }

    private static boolean printable(int code) {
        return switch (Character.getType(code)) {
            case Character.CONTROL, Character.FORMAT, Character.SURROGATE, Character.PRIVATE_USE,
                    Character.UNASSIGNED, Character.LINE_SEPARATOR, Character.PARAGRAPH_SEPARATOR -> false;
            case Character.SPACE_SEPARATOR -> code == ' ';
            default -> true;
        };
    }

    private static Map<?,?> schema(Map<?,?> doc, Map<?,?> snapshot, boolean bound) {
        if (bound) {
            require(doc.get("package").equals(snapshot.get("id"))
                            && doc.get("automation").equals(snapshot.get("automation"))
                            && doc.get("version").equals(snapshot.get("version")),
                    "Package identity mismatch. Verify package ID, parent automation and exact version.");
            require(Boolean.FALSE.equals(snapshot.get("archived")),
                    "Use an active package export with archived set to false.");
            snapshot = object(snapshot.get("schema"), "Restore the package schema.");
        } else {
            require(!snapshot.containsKey("schema") && !snapshot.containsKey("automation"),
                    "Use --package for the entire package or --schema for just the exported schema.");
        }
        return object(snapshot.get("inputs"), "Check the exported schema for an inputs object.");
    }

    private static final class Counts {
        int supplied, defaulted, absent, nulls, unchecked;

        void accept(int index, Object type, Object value, boolean required, boolean explicit) {
            String where = "Input " + index + " in schema order";
            if (value == null) {
                require(!required, where + " is required. Supply a non-null value or correct the default.");
                if (explicit) nulls++;
                else absent++;
                return;
            }
            if (explicit) supplied++;
            else defaulted++;
            String kind = type instanceof String s ? s : "";
            boolean valid = switch (kind) {
                case "String" -> value instanceof String;
                case "Int" -> value instanceof Long;
                case "Boolean", "Bool" -> value instanceof Boolean;
                case "Float" -> value instanceof Number;
                default -> {
                    unchecked++;
                    yield true;
                }
            };
            if (!valid) throw new IllegalArgumentException(where + " expects " + kind
                    + (explicit ? ". Correct the supplied value." : ". Correct the default or supply an override."));
        }
    }

    static void validate(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                         List<String> warnings) throws Exception {
        boolean bound = opts.containsKey("package");
        String scope = bound ? "package" : "schema";
        require(bound != opts.containsKey("schema") && Set.of("input", "out", scope).containsAll(opts.keySet()),
                "Use exactly one of --package and --schema. Omit all API, Python and permission options.");
        var doc = read(opts, "input", manifest);
        var inputs = request(doc);
        var fields = schema(doc, read(opts, scope, manifest), bound);
        require(fields.keySet().containsAll(inputs.keySet()), "Remove input names missing from the exported schema.");
        var counts = new Counts();
        int index = 0;
        for (var entry : fields.entrySet()) {
            index++;
            var spec = object(entry.getValue(), "Check field " + index + " in schema order. Expected an object.");
            require(!spec.containsKey("required") || spec.get("required") instanceof Boolean,
                    "Check field " + index + " in schema order. The required flag must be Boolean.");
            boolean explicit = inputs.containsKey(entry.getKey());
            Object value = explicit ? inputs.get(entry.getKey()) : spec.get("default");
            counts.accept(index, spec.get("type"), value, Boolean.TRUE.equals(spec.get("required")), explicit);
        }
        String status = counts.unchecked == 0 ? "LOCAL_CHECKED" : "LOCAL_PARTIAL";
        warnings.add(status + ". Offline RHEO check only. No platform call or submission. "
                + "Verify the current deployment, permissions, input semantics and charges separately.");
        if (!bound) warnings.add("Schema only. Verify package identity, version and archive status using --package.");
        if (counts.unchecked > 0) warnings.add("WARNING. Manually verify " + counts.unchecked
                + " non-null inputs with unsupported or missing type declarations before any submission.");
        if (counts.defaulted > 0) warnings.add("Checked " + counts.defaulted
                + " defaults without inserting them into the request. Confirm them against the active package.");
        if (counts.nulls > 0) warnings.add("Explicit null suppresses fallback in this check. Verify platform handling.");
        Files.writeString(dir.resolve("validation.tsv"),
                "scope\tstatus\tfields\tsupplied\tdefaulted\tabsent\tnulls\tunchecked\n"
                        + String.join("\t", scope, status, "" + fields.size(), "" + counts.supplied,
                        "" + counts.defaulted, "" + counts.absent, "" + counts.nulls, "" + counts.unchecked) + "\n");
    }
}
