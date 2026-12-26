/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SevenBridgesOutputsTest {
    @TempDir Path root;
    private static final String PRIVATE = "private-test-value";
    private static final String ID = "34ac0291-8ef0-4712-b33c-5788ae9b32ad";
    private static final String EXPECTED = """
            {"project":"owner/project","app":"owner/project/app/1","task":"%s","ports":{
              "reads":{"type":"File[]","count":2,"secondary":1},
              "qc":{"type":"File"}}}
            """.formatted(ID);
    private static final String TASK = """
            {"project":"owner/project","id":"%s","app":"owner/project/app/1","status":"COMPLETED",
             "name":"private-test-value","errors":[],"outputs":{
               "qc":{"class":"File","path":"555555555555555555555555"},
               "other":{"class":"File","path":"private-test-value"},
               "reads":[
                {"class":"File","path":"111111111111111111111111","name":"private-test-value",
                 "secondaryFiles":[{"class":"File","path":"222222222222222222222222"}]},
                {"class":"File","path":"333333333333333333333333",
                 "secondaryFiles":[{"class":"File","path":"444444444444444444444444"}]}]}}
            """.formatted(ID);

    private Path check(int code, String request, String task, String... extra) throws IOException {
        Path dir = Files.createTempDirectory(root, "case");
        Path input = dir.resolve("expected.json"), export = dir.resolve("task.json"), dest = dir.resolve("out");
        if (request != null) Files.writeString(input, request);
        if (task != null) Files.writeString(export, task);
        var args = new ArrayList<>(List.of("outputs", "--input", input.toString(),
                "--task", export.toString(), "--out", dest.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var output = new PrintStream(bytes)) {
            assertEquals(code, SevenBridgesTaskCli.run(args.toArray(String[]::new), output, output), bytes::toString);
        }
        String marker = code == 3 ? "SKIP3" : "FAIL2";
        if (code != 0) assertTrue(bytes.toString().contains(marker), bytes::toString);
        assertFalse(bytes.toString().contains(PRIVATE));
        assertEquals(code == 0, Files.exists(dest.resolve("outputs.tsv")));
        if (extra.length > 0 && !Files.exists(dest)) return dest;
        assertEquals(code, ((Number) ((Map<?,?>) SimpleJson.parse(
                Files.readString(dest.resolve("analysis-status.json")))).get("exit_code")).intValue());
        if (code != 0) assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
        for (String file : List.of("task.py", "reply.tmp")) assertFalse(Files.exists(dest.resolve(file)));
        try (var paths = Files.walk(dest)) {
            for (Path p : paths.filter(Files::isRegularFile).toList())
                assertFalse(Files.readString(p).contains(PRIVATE), p::toString);
        }
        return dest;
    }

    @Test void preservesRequestedOrderAndSidecarLinksWithoutExportingExtraPorts() throws IOException {
        Path dir = check(0, EXPECTED, TASK);
        assertEquals(List.of(
                "port\tindex\trole\tsecondary_index\tclass\tfile_id",
                "reads\t1\tPRIMARY\t0\tFile\t111111111111111111111111",
                "reads\t1\tSECONDARY\t1\tFile\t222222222222222222222222",
                "reads\t2\tPRIMARY\t0\tFile\t333333333333333333333333",
                "reads\t2\tSECONDARY\t1\tFile\t444444444444444444444444",
                "qc\t1\tPRIMARY\t0\tFile\t555555555555555555555555"),
                Files.readAllLines(dir.resolve("outputs.tsv")));
        String warnings = Files.readString(dir.resolve("WARNINGS.md")).toLowerCase(Locale.ROOT);
        assertTrue(warnings.contains("port") || warnings.contains("unrequested"), warnings);
    }

    @Test void requiresTaskIdentityAndExactAppRevision() throws IOException {
        for (String task : List.of(TASK.replace(ID, "44ac0291-8ef0-4712-b33c-5788ae9b32ad"),
                TASK.replace("\"project\":\"owner/project\"", "\"project\":\"owner/other\""),
                TASK.replace("/app/1", "/app/10"), TASK.replace("\"id\"", "\"task\""),
                "{" + TASK.substring(TASK.indexOf("\"outputs\""))))
            check(2, EXPECTED, task);
    }

    @Test void refusesFilesEvenIfPresentOnUnsuccessfulOrBatchTasks() throws IOException {
        for (String state : List.of("DRAFT", "RUNNING", "FINISHED", "FAILED", "ABORTED", "completed"))
            check(2, EXPECTED, TASK.replace("COMPLETED", state));
        check(2, EXPECTED, TASK.replace("\"errors\":[]", "\"errors\":[\"private-test-value\"]"));
        check(2, EXPECTED, TASK.replace("\"errors\":[]", "\"batch\":true"));
    }

    @Test void rejectsInvalidPortContractsAndAmbiguousJson() throws IOException {
        for (String request : List.of(EXPECTED.replace("\"count\":2,", ""),
                EXPECTED.replace("\"count\":2", "\"count\":2.5"),
                EXPECTED.replace("\"count\":2", "\"count\":\"2\""),
                EXPECTED.replace("\"secondary\":1", "\"secondary\":-1"),
                EXPECTED.replace("\"type\":\"File\"", "\"type\":\"File\",\"count\":1"),
                EXPECTED.replace("\"qc\":", "\"reads\":"), EXPECTED.replace("/app/1", "/app/latest"),
                EXPECTED.replace("\"ports\":", "\"private-test-value\":null,\"ports\":")))
            check(2, request, TASK);
        check(2, EXPECTED, TASK.replace("\"qc\":", "\"qc\":null,\"qc\":"));
    }

    @Test void rejectsWrongShapeMissingPortsOrCountsWithoutPartialRows() throws IOException {
        for (String request : List.of(EXPECTED.replace("\"qc\"", "\"missing\""),
                EXPECTED.replace("\"count\":2", "\"count\":1"),
                EXPECTED.replace("\"count\":2", "\"count\":3"),
                EXPECTED.replace(",\"secondary\":1", ""),
                EXPECTED.replace("\"secondary\":1", "\"secondary\":2"),
                EXPECTED.replace("\"File[]\",\"count\":2", "\"File\""),
                EXPECTED.replace("\"type\":\"File\"", "\"type\":\"File[]\",\"count\":1")))
            check(2, request, TASK);
        check(2, EXPECTED, TASK.replace("\"outputs\":", "\"outputs\":null,\"old\":"));
        check(2, EXPECTED, TASK.replace("\"qc\":", "\"qc\":null,\"prior\":"));
    }

    @Test void rejectsMalformedOrRepeatedFileReferences() throws IOException {
        for (String path : List.of("", "file:///private-test-value", "../private-test-value",
                "https://example.invalid/private-test-value", "private-test-value\\tbad"))
            check(2, EXPECTED, TASK.replace("555555555555555555555555", path));
        check(2, EXPECTED, TASK.replace("333333333333333333333333", "111111111111111111111111"));
        check(2, EXPECTED, TASK.replace("444444444444444444444444", "111111111111111111111111"));
        check(2, EXPECTED, TASK.replace("\"class\":\"File\",\"path\":\"444", "\"class\":\"Folder\",\"path\":\"444"));
        check(2, EXPECTED, TASK.replace("\"class\":\"File\",\"path\":\"555", "\"class\":\"Folder\",\"path\":\"555"));
        check(2, EXPECTED, TASK.replace("\"path\":\"444", "\"secondaryFiles\":[{}],\"path\":\"444"));
    }

    @Test void missingLocalFilesAreSkipped() throws IOException {
        check(3, null, TASK);
        check(3, EXPECTED, null);
    }

    @Test void neverMixesOfflineAndRemoteOptions() throws IOException {
        check(2, EXPECTED, TASK, "--python", "absent");
        check(2, EXPECTED, TASK, "--allow", "start-task");
        check(2, EXPECTED, TASK, "--live", "eu");
        check(2, EXPECTED, TASK, "--test-port", "8443");
    }
}
