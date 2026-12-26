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
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.yaml.snakeyaml.Yaml;
import static org.junit.jupiter.api.Assertions.*;

class RheoReportCliTest {
    @TempDir Path root;
    private static final String AUTOMATION = "00000001-0002-4003-8004-000000000005";
    private static final String PACKAGE = "00000011-0012-4013-8014-000000000015";
    private static final String FIRST = "00000021-0022-4023-8024-000000000025";
    private static final String SECOND = "00000031-0032-4033-8034-000000000035";
    private static final String EXPECTED = """
            {"automation":"%s","package":"%s","version":"v7.hidden-revision","run":"%s"}
            """.formatted(AUTOMATION, PACKAGE, FIRST);
    private static final String FAILED = """
            {"id":"%s","automation":{"id":"%s"},"name":"hidden-name",
             "package":{"id":"%s","automation":"%s","version":"v7.hidden-revision"},
             "status":"FAILED","settings":{"hidden-key":"hidden-value"}}
            """.formatted(FIRST, AUTOMATION, PACKAGE, AUTOMATION);
    private static final String HEADER =
            "ordinal\tstatus\tqueue_ms\truntime_ms\tdeclared\tpresent\tnulls\tabsent\tunexpected\treview";
    private static final String UNKNOWN = "\tNA\tNA\tNA\tNA\tNA\tNA\tNA\t";

    private static void checkPrivate(String text) {
        for (String value : List.of("hidden-", AUTOMATION, PACKAGE, FIRST, SECOND))
            assertFalse(text.contains(value), () -> "Disclosed " + value);
    }

    private Path invoke(int code, String expected, String exports, String... extra) throws IOException {
        Path dir = Files.createTempDirectory(root, "hidden-case");
        Path input = dir.resolve("hidden-input.json"), runs = dir.resolve("hidden-exports.json");
        Path dest = dir.resolve("report");
        Files.writeString(input, expected);
        var args = new ArrayList<>(List.of("rheo-report", "--input", input.toString(), "--out", dest.toString()));
        if (exports != null) {
            Files.writeString(runs, exports);
            args.addAll(List.of("--runs", runs.toString()));
        }
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(code, SevenBridgesTaskCli.run(args.toArray(String[]::new), stream, stream), bytes::toString);
        }
        String console = bytes.toString(StandardCharsets.UTF_8);
        checkPrivate(console);
        if (Files.exists(dest)) {
            try (var paths = Files.walk(dest)) {
                for (Path file : paths.filter(Files::isRegularFile).toList()) {
                    checkPrivate(dest.relativize(file).toString());
                    checkPrivate(Files.readString(file));
                }
            }
        }
        if (code == 0) {
            Map<?,?> manifest = new Yaml().load(Files.readString(dest.resolve("manifest.yaml")));
            assertEquals(FollowupSupport.hash(input), manifest.get("input_sha256"));
            assertEquals(FollowupSupport.hash(runs), manifest.get("runs_sha256"));
        } else {
            String flag = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(console.contains(flag), console);
            assertFalse(Files.exists(dest.resolve("run-report.tsv")));
            if (extra.length == 0) assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(flag));
        }
        if (extra.length == 0) {
            String status = code == 0 ? "completed" : code == 3 ? "skipped" : "failed";
            assertEquals(Map.of("status", status, "exit_code", (long) code),
                    SimpleJson.parse(Files.readString(dest.resolve("analysis-status.json"))));
        }
        return dest;
    }

    @Test void failedAndMissingRunsStayInExpectedOrderWithVisibleWarnings() throws IOException {
        String batch = "[" + EXPECTED.replace(FIRST, SECOND) + "," + EXPECTED + "]";
        Path dir = invoke(0, batch, "[" + FAILED + "]");
        assertEquals(List.of(HEADER, "1\tMISSING" + UNKNOWN + "MISSING", "2\tFAILED" + UNKNOWN + "STOP"),
                Files.readAllLines(dir.resolve("run-report.tsv")));
        String warnings = Files.readString(dir.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("FAILED") && warnings.contains("MISSING"), warnings);
    }

    @Test void singleObjectsAcceptAbortedRunWithoutExposingSettings() throws IOException {
        Path dir = invoke(0, EXPECTED, FAILED.replace("FAILED", "ABORTED"));
        assertEquals(List.of(HEADER, "1\tABORTED" + UNKNOWN + "STOP"),
                Files.readAllLines(dir.resolve("run-report.tsv")));
    }

    @Test void missingExportsSkipAnalysis() throws IOException {
        invoke(3, EXPECTED, null);
    }

    @Test void malformedAndDuplicateExportsNeverLeaveAPartialTable() throws IOException {
        invoke(2, EXPECTED, FAILED.replace("\"FAILED\"", "\"FAILED\",\"status\":\"FINISHED\""));
        invoke(2, EXPECTED, "[" + FAILED + "," + FAILED + "]");
        invoke(2, EXPECTED, "[{\"hidden-key\":");
    }

    @Test void offlineCommandRejectsLiveOptions() throws IOException {
        invoke(2, EXPECTED, FAILED, "--live", "eu");
    }
}
