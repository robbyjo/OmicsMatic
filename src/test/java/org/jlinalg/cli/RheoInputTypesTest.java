/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class RheoInputTypesTest {
    @TempDir Path root;
    private static final String AUTO = "aa84b2e2-12ba-4026-b935-3832f506aae6";
    private static final String PACKAGE = "f682563a-0706-4a11-8a94-e915c216b54d";
    private static final String VERSION = "v1.private-case";
    private static final String HEADER = "scope\tstatus\tfields\tsupplied\tdefaulted\tabsent\tnulls\tunchecked";
    private static final String SUPPLIED = "LOCAL_CHECKED\t1\t1\t0\t0\t0\t0";
    private static final String DEFAULTED = "LOCAL_CHECKED\t1\t0\t1\t0\t0\t0";

    private static void checkPrivate(String text) {
        for (String item : List.of(AUTO, PACKAGE, VERSION, "privateField", "sensitive_", "private-case"))
            assertFalse(text.contains(item), () -> "Report disclosed " + item);
    }

    // Null expectation denotes a failed local check with no validation table.
    private void check(String scope, String fields, String supplied, String expected) throws IOException {
        Path dir = Files.createTempDirectory(root, "case");
        Path input = dir.resolve("sensitive_request.json"), snapshot = dir.resolve("sensitive_export.json");
        Path out = dir.resolve("out");
        String request = """
                {"automation":"%s","package":"%s","version":"%s","inputs":{%s}}
                """.formatted(AUTO, PACKAGE, VERSION, supplied);
        String schema = "{\"inputs\":{" + fields + "}}";
        String export = scope.equals("schema") ? schema : """
                {"id":"%s","automation":"%s","version":"%s","archived":false,"schema":%s}
                """.formatted(PACKAGE, AUTO, VERSION, schema);
        Files.writeString(input, request);
        Files.writeString(snapshot, export);
        String[] args = {"rheo-validate", "--input", input.toString(), "--" + scope,
                snapshot.toString(), "--out", out.toString()};
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer, true, StandardCharsets.UTF_8)) {
            assertEquals(expected == null ? 2 : 0, SevenBridgesTaskCli.run(args, log, log), buffer::toString);
        }
        String console = buffer.toString(StandardCharsets.UTF_8);
        checkPrivate(console);
        assertEquals(request, Files.readString(input));
        assertEquals(export, Files.readString(snapshot));
        try (var paths = Files.walk(out)) {
            for (Path p : paths.filter(Files::isRegularFile).toList()) {
                checkPrivate(p.getFileName().toString());
                checkPrivate(Files.readString(p));
            }
        }
        for (String file : List.of("automation.tsv", "task.tsv", "reply.tmp", "task.py"))
            assertFalse(Files.exists(out.resolve(file)), file);
        Path table = out.resolve("validation.tsv");
        String warning = Files.readString(out.resolve("WARNINGS.md"));
        if (expected == null) {
            assertFalse(Files.exists(table));
            assertTrue(console.contains("FAIL2"), console);
            assertTrue(warning.contains("FAIL2"), warning);
        } else {
            assertEquals(List.of(HEADER, scope + "\t" + expected), Files.readAllLines(table));
            assertTrue(warning.contains(expected.split("\t")[0]), warning);
            String manifest = Files.readString(out.resolve("manifest.yaml"));
            assertTrue(manifest.contains(FollowupSupport.hash(input)));
            assertTrue(manifest.contains(FollowupSupport.hash(snapshot)));
        }
    }

    private void effective(String type, String value, boolean valid) throws IOException {
        String field = "\"privateField\":{\"type\":\"" + type + "\",\"required\":true";
        check("schema", field + "}", "\"privateField\":" + value, valid ? SUPPLIED : null);
        check("package", field + ",\"default\":" + value + "}", "", valid ? DEFAULTED : null);
    }

    @ParameterizedTest @ValueSource(strings = {"File", "Folder"})
    void fileAndFolderNeedDirectPlatformIds(String type) throws IOException {
        effective(type, "\"sensitive_id-127\"", true);
        for (String value : List.of("\"\"", "\"sensitive_owner/path\"", "\"sensitive_a\\\\file\"",
                "{\"class\":\"" + type + "\",\"path\":\"sensitive_id\"}", "13"))
            effective(type, value, false);
    }

    @Test void projectNeedsAnOwnerAndSlug() throws IOException {
        effective("Project", "\"sensitive_owner/study-2026\"", true);
        for (String invalid : List.of("sensitive_owner", "sensitive_owner/", "/slug",
                "sensitive_owner/../slug", "sensitive_owner/not a slug", "sensitive_owner/slug/extra"))
            effective("Project", "\"" + invalid + "\"", false);
    }

    @ParameterizedTest @ValueSource(strings = {"VolumeFile", "VolumeFolder"})
    void volumeNeedsAnOwnedVolumeAndRelativePath(String type) throws IOException {
        effective(type, "\"sensitive_owner/vol:batch 1/reads 2\"", true);
        for (String invalid : List.of("sensitive_owner/vol", "vol:file", "sensitive_owner/:file",
                "sensitive_owner/vol:", "sensitive_owner/vol:/file", "sensitive_owner/vol:dir/",
                "sensitive_owner/vol:a//b", "sensitive_owner/vol:a/../b", "sensitive_owner/vol:a/./b",
                "sensitive_owner/vol:../file", "sensitive_owner/vol:a\\\\b"))
            effective(type, "\"" + invalid + "\"", false);
    }

    @ParameterizedTest @ValueSource(strings = {"File", "Folder", "Project", "VolumeFile", "VolumeFolder",
            "str", "String", "bool", "Bool", "Boolean", "int", "Int", "float", "Float"})
    void listsCheckEveryElementAndPreserveEmptyArrays(String item) throws IOException {
        String valid = switch (item) {
            case "File", "Folder" -> "\"sensitive_id\"";
            case "Project" -> "\"sensitive_owner/project\"";
            case "VolumeFile", "VolumeFolder" -> "\"sensitive_owner/vol:a b/c\"";
            case "str", "String" -> "\"sensitive_string\"";
            case "bool", "Bool", "Boolean" -> "false";
            case "int", "Int" -> "0";
            default -> "0.5";
        };
        String invalid = switch (item) {
            case "File", "Folder" -> "\"sensitive_id/path\"";
            case "Project", "VolumeFile", "VolumeFolder" -> "\"sensitive_owner\"";
            case "int", "Int" -> "1.0";
            case "float", "Float" -> "true";
            default -> "1";
        };
        String type = "List[" + item + "]";
        effective(type, "[]", true);
        effective(type, "[" + valid + "," + valid + "]", true);
        effective(type, valid, false);
        effective(type, "[" + valid + "," + invalid + "]", false);
        effective(type, "[" + valid + ",null]", false);
    }

    @Test void onlyActiveDefaultsParticipateAndNullIsDistinctFromMissing() throws IOException {
        String fields = """
                "privateField":{"type":"List[File]","required":true,"default":["bad/path"]},
                "nullable":{"type":"Project","default":"missing-slug"},
                "enabled":{"type":"List[bool]","default":[false]},
                "omitted":{"type":"Folder"},
                "ratio":{"type":"List[float]","default":[0,0.5]}
                """;
        check("package", fields, "\"privateField\":[\"sensitive_id\"],\"nullable\":null",
                "LOCAL_CHECKED\t5\t1\t2\t1\t1\t0");
        check("package", fields, "\"privateField\":null,\"nullable\":null", null);
    }

    @Test void unsupportedTypesStayPartialAndBareListStillRequiresAnArray() throws IOException {
        String fields = """
                "privateField":{"type":"List"},
                "custom":{"type":"List[Unknown]","default":["sensitive_value"]},
                "choice":{"type":"Enum","default":"sensitive_enum"},
                "inactive":{"type":"Unknown","default":null}
                """;
        check("schema", fields, "\"privateField\":[\"sensitive_id\"]", "LOCAL_PARTIAL\t4\t1\t2\t1\t0\t3");
        check("schema", fields, "\"privateField\":\"sensitive_id\"", null);
    }

    @Test void nestedDefaultsAreCheckedOnlyWhenUsed() throws IOException {
        for (String value : List.of("{\"class\":\"File\",\"path\":\"../sensitive_file\"}",
                "{\"class\":\"Folder\",\"path\":\"sensitive_owner/dir\"}",
                "{\"api-key\":\"sensitive_secret\"}")) {
            String fields = "\"privateField\":{\"type\":\"OtherPort\",\"default\":[{\"nested\":[" + value + "]}]}";
            check("package", fields, "", null);
            check("package", fields, "\"privateField\":null", "LOCAL_CHECKED\t1\t0\t0\t0\t1\t0");
            check("package", fields, "\"privateField\":\"sensitive_override\"", "LOCAL_PARTIAL\t1\t1\t0\t0\t0\t1");
        }
    }

    @Test void partialCheckWarnsWithoutImplyingAStartedRun() throws IOException {
        String row = String.join("\t", "rheo-check", AUTO, PACKAGE, VERSION, "-", "PARTIAL", "-");
        var warnings = new ArrayList<String>();
        SevenBridgesRheo.write("rheo-check", row, root, warnings);
        assertEquals(row, Files.readAllLines(root.resolve("automation.tsv")).get(1));
        assertFalse(warnings.isEmpty());
        assertTrue(warnings.get(0).contains("PARTIAL"), warnings::toString);
        checkPrivate(String.join("\n", warnings));
        assertThrows(IOException.class, () -> SevenBridgesRheo.write("rheo-run",
                row.replace("rheo-check", "rheo-run").replace("\t-\tPARTIAL", "\t" + AUTO + "\tPARTIAL"),
                Files.createDirectory(root.resolve("invalid")), new ArrayList<>()));
    }
}
