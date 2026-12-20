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

class SevenBridgesValidationTest {
    @TempDir Path root;
    private static final String AUTOMATION = "aa84b2e2-12ba-4026-b935-3832f506aae6";
    private static final String PACKAGE = "f682563a-0706-4a11-8a94-e915c216b54d";
    private static final String VERSION = "v7.private-test";
    private static final String REQUEST = "private-request-filename.json";
    private static final String EXPORT = "private-export-filename.json";
    private static final String HEADER = "scope\tstatus\tfields\tsupplied\tdefaulted\tabsent\tnulls\tunchecked";
    private static final String IDS = "\"automation\":\"" + AUTOMATION + "\",\"package\":\"" + PACKAGE
            + "\",\"version\":\"" + VERSION + "\"";
    private static final String REQUIRED = """
            {"inputs":{"privateField":{"type":"String","required":true,"default":"private-fallback"}}}
            """;

    private static String request(String inputs) {
        return "{" + IDS + ",\"inputs\":" + inputs + "}";
    }

    private static String runRequest(String memory) {
        return "{" + IDS + ",\"inputs\":{},\"name\":\"private-job\",\"memory_limit\":" + memory + "}";
    }

    private static String exported(String schema) {
        return "{\"id\":\"" + PACKAGE + "\",\"automation\":\"" + AUTOMATION + "\",\"version\":\""
                + VERSION + "\",\"archived\":false,\"schema\":" + schema + "}";
    }

    private static void checkPrivate(String text) {
        for (String needle : List.of(REQUEST, EXPORT, AUTOMATION, PACKAGE, VERSION,
                "privateField", "private-extra", "private-fallback", "private-job", "private-value"))
            assertFalse(text.contains(needle), () -> "Disclosed " + needle);
    }

    private Path invoke(int code, String scope, String request, String export, String... extra) throws IOException {
        Path dir = Files.createTempDirectory(root, "validation");
        Path input = dir.resolve(REQUEST), definition = dir.resolve(EXPORT), dest = dir.resolve("output");
        if (request != null) Files.writeString(input, request);
        if (export != null) Files.writeString(definition, export);
        var args = new ArrayList<>(List.of("rheo-validate", "--input", input.toString(), "--out", dest.toString()));
        if (scope != null) args.addAll(List.of("--" + scope, definition.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var output = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(code, SevenBridgesTaskCli.run(args.toArray(String[]::new), output, output), bytes::toString);
        }
        String console = bytes.toString(StandardCharsets.UTF_8);
        checkPrivate(console);
        if (code != 0) assertTrue(console.contains(code == 3 ? "SKIP3" : "FAIL2"), console);
        if (Files.exists(dest)) {
            try (var paths = Files.walk(dest)) {
                for (Path p : paths.filter(Files::isRegularFile).toList()) {
                    checkPrivate(p.getFileName().toString());
                    checkPrivate(Files.readString(p));
                }
            }
        }
        for (String file : List.of("task.tsv", "automation.tsv", "task.py", "reply.tmp"))
            assertFalse(Files.exists(dest.resolve(file)), file);
        if (request != null) assertEquals(request, Files.readString(input));
        if (export != null) assertEquals(export, Files.readString(definition));
        if (code != 0) {
            assertFalse(Files.exists(dest.resolve("validation.tsv")));
            if (extra.length == 0 && scope != null) {
                String warning = Files.readString(dest.resolve("WARNINGS.md"));
                assertTrue(warning.contains(code == 3 ? "SKIP3" : "FAIL2"), warning);
            }
        } else {
            String manifest = Files.readString(dest.resolve("manifest.yaml"));
            assertTrue(manifest.contains(FollowupSupport.hash(input)));
            assertTrue(manifest.contains(FollowupSupport.hash(definition)));
        }
        return dest;
    }

    private void valid(String scope, String request, String schema, String counts) throws IOException {
        Path dest = invoke(0, scope, request, scope.equals("package") ? exported(schema) : schema);
        assertEquals(List.of(HEADER, scope + "\t" + counts), Files.readAllLines(dest.resolve("validation.tsv")));
    }

    @Test void packageSeparatesSuppliedFallbackAbsentAndExplicitNull() throws IOException {
        String schema = """
                {"inputs":{
                  "privateField":{"type":"String","required":true,"default":"private-fallback"},
                  "optional":{"type":"String","default":"private-fallback"},
                  "absent":{"type":"String","default":null},
                  "flag":{"type":"Bool","required":true,"default":false},
                  "count":{"type":"Int","required":true},
                  "threshold":{"type":"Float","required":true},
                  "toggle":{"type":"Boolean","required":true}
                }}
                """;
        valid("package", request("""
                {"optional":null,"count":0,"threshold":0.0,"toggle":false}
                """), schema, "LOCAL_CHECKED\t7\t3\t2\t1\t1\t0");
    }

    @Test void suppliedStringOverridesInvalidDefaultWithoutRewritingInputs() throws IOException {
        valid("schema", request("{\"privateField\":\"private-value\"}"),
                REQUIRED.replace("\"private-fallback\"", "false"), "LOCAL_CHECKED\t1\t1\t0\t0\t0\t0");
    }

    @Test void explicitNullDoesNotActivateARequiredDefault() throws IOException {
        invoke(2, "package", request("{\"privateField\":null}"), exported(REQUIRED));
    }

    @ParameterizedTest @ValueSource(strings = {"1", "4000"})
    void completeRunRequestAcceptsBothMemoryBounds(String limit) throws IOException {
        valid("package", runRequest(limit), REQUIRED, "LOCAL_CHECKED\t1\t0\t1\t0\t0\t0");
    }

    @Test void runRequestDoesNotNeedAMemorySetting() throws IOException {
        valid("schema", "{" + IDS + ",\"name\":\"private-job\",\"inputs\":{}}", REQUIRED,
                "LOCAL_CHECKED\t1\t0\t1\t0\t0\t0");
    }

    @ParameterizedTest @ValueSource(strings = {"0", "-1", "4001", "1.0", "false", "\"32\""})
    void rejectsInvalidRunMemory(String limit) throws IOException {
        invoke(2, "schema", runRequest(limit), REQUIRED);
    }

    @ParameterizedTest @ValueSource(strings = {"false", "42", "{}", "[]", "null"})
    void invalidRequiredStringDefaultCannotSatisfyOmittedInput(String value) throws IOException {
        invoke(2, "package", request("{}"), exported(REQUIRED.replace("\"private-fallback\"", value)));
    }

    @ParameterizedTest @ValueSource(strings = {
            "\"String\",\"default\":42", "\"Int\",\"default\":true",
            "\"Boolean\",\"default\":1", "\"Bool\",\"default\":\"false\"",
            "\"Float\",\"default\":\"1.2\"", "\"String\",\"required\":\"true\""})
    void rejectsIncorrectDeclaredDefaultsAndFlags(String field) throws IOException {
        invoke(2, "schema", request("{}"), "{\"inputs\":{\"privateField\":{\"type\":" + field + "}}}");
    }

    @Test void nonNullUnknownTypesAreReportedAsPartial() throws IOException {
        String schema = """
                {"inputs":{"privateField":{"type":"OtherPort","required":true},
                           "other":{"type":"OtherPort","default":"private-fallback"}}}
                """;
        valid("schema", request("{\"privateField\":\"private-value\"}"), schema,
                "LOCAL_PARTIAL\t2\t1\t1\t0\t0\t2");
    }

    @Test void invalidBindingsAndMissingOrMalformedArchiveFlagFail() throws IOException {
        String pkg = exported(REQUIRED);
        for (String value : List.of(pkg.replace(AUTOMATION, PACKAGE), pkg.replace(PACKAGE, AUTOMATION),
                pkg.replace(VERSION, "other"), pkg.replace("false", "true"),
                pkg.replace("false", "0"), pkg.replace("\"archived\":false,", "")))
            invoke(2, "package", request("{}"), value);
    }

    @Test void inputShapeAndIdentityAreCheckedEvenWithoutDeploymentMetadata() throws IOException {
        for (String value : List.of("{" + IDS + "}", request("[]"), request("null"),
                request("{}").replace(AUTOMATION, "invalid"), request("{}").replace(PACKAGE, "invalid"),
                request("{}").replace(VERSION, ""), request("{\"private-extra\":1}"),
                request("{\"privateField\":false}"), "{" + IDS + ",\"inputs\":{},\"name\":\"  \"}",
                "{" + IDS + ",\"inputs\":{},\"memory_limit\":1024}",
                "{" + IDS + ",\"inputs\":{},\"private-extra\":\"private-value\"}"))
            invoke(2, "schema", value, REQUIRED);
    }

    @ParameterizedTest @ValueSource(strings = {"[]", "{", "{}", "{\"inputs\":[]}",
            "{\"inputs\":{\"privateField\":null}}", "{\"inputs\":null,\"inputs\":{}}"})
    void malformedSchemaYieldsNoTable(String value) throws IOException {
        invoke(2, "schema", request("{}"), value);
    }

    @Test void rejectsRepeatedJsonKeysTrailingDataAndNonFiniteValues() throws IOException {
        for (String value : List.of(request("{\"privateField\":null,\"privateField\":\"private-value\"}"),
                request("{}") + " true", request("{\"privateField\":NaN}"),
                request("{\"privateField\":1e999}"), "{", "[]"))
            invoke(2, "package", value, exported(REQUIRED));
    }

    @Test void skipsAbsentDocumentsWithoutPrintingPaths() throws IOException {
        invoke(3, "package", null, exported(REQUIRED));
        invoke(3, "schema", request("{}"), null);
        invoke(3, "package", request("{}"), null);
    }

    @Test void sameRequestSizeLimitAsHostedAdapter() throws IOException {
        String doc = request("{}");
        String padded = doc + " ".repeat(2 * 1024 * 1024 - doc.getBytes(StandardCharsets.UTF_8).length);
        invoke(0, "schema", padded, REQUIRED);
        invoke(2, "schema", padded + " ", REQUIRED);
    }

    @Test void requiresExactlyOneLocalDefinition() throws IOException {
        invoke(2, null, request("{}"), REQUIRED);
        invoke(2, "package", request("{}"), exported(REQUIRED), "--schema", root.resolve(EXPORT).toString());
    }

    @ParameterizedTest @ValueSource(strings = {"--live", "--test-port", "--test-ca", "--python", "--allow"})
    void rejectsRemoteAndInterpreterOptions(String option) throws IOException {
        invoke(2, "package", request("{}"), exported(REQUIRED), option, "unused");
    }
}
