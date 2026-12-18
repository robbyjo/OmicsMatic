/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class HyPhyTest {
    @TempDir Path root;

    private Path file(String name, String body) throws IOException {
        return Files.writeString(root.resolve(name), body, UTF_8);
    }

    private record Console(String out, String err) {}

    private Console invoke(int expected, String... args) {
        var out = new ByteArrayOutputStream();
        var err = new ByteArrayOutputStream();
        try (var stdout = new PrintStream(out, true, UTF_8);
             var stderr = new PrintStream(err, true, UTF_8)) {
            assertEquals(expected, HyPhyCli.run(args, stdout, stderr), () -> err.toString(UTF_8));
        }
        return new Console(out.toString(UTF_8), err.toString(UTF_8));
    }

    private void status(Path dir, String name, int code) throws IOException {
        Object json = ScviRecipeJson.parse(Files.readString(dir.resolve("analysis-status.json"), UTF_8));
        var values = assertInstanceOf(Map.class, json);
        assertEquals(name, values.get("status"));
        assertEquals(BigDecimal.valueOf(code), values.get("exit_code"));
        assertFalse(Files.exists(dir.resolve("run")));
    }

    private void diagnosticsOnly(Path dir, Console console, int code) throws IOException {
        status(dir, code == 3 ? "skipped" : "failed", code);
        String marker = code == 3 ? "SKIP3" : "FAIL2";
        assertTrue(console.err().contains(marker), console::err);
        assertTrue(console.out().contains("WARNINGS.md"), console::out);
        assertTrue(Files.readString(dir.resolve("WARNINGS.md"), UTF_8).contains(marker));
        try (var files = Files.list(dir)) {
            assertEquals(List.of("WARNINGS.md", "analysis-status.json", "manifest.yaml"),
                    files.map(p -> p.getFileName().toString()).sorted().toList());
        }
    }

    @Test void helpExplainsModesAndRemediation() {
        var help = invoke(0, "busted", "--help");
        for (String keyword : List.of("busted", "summarize", "screen", "2.5.14", "SKIP3", "FAIL2"))
            assertTrue(help.out().contains(keyword), keyword);
        assertTrue(help.err().isEmpty());
    }

    @Test void dispatcherRunsNativeScreenWithProvenanceAndNoImplicitLog() throws IOException {
        Path stats = file("family data.tsv", "code\tdnds\nNOV1\t0.49999\nNOV2\t0.5\n");
        Path dir = root.resolve("family decisions");
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            assertEquals(0, JLinAlgCli.run(new String[]{"hyphy", "screen", "--stats", stats.toString(),
                            "--out", dir.toString(), "--no-config", "--no-log"}, stream, stream),
                    () -> bytes.toString(UTF_8));
        }
        status(dir, "completed", 0);
        assertFalse(Files.exists(root.resolve("family decisions.log")));
        assertTrue(Files.readString(dir.resolve("families.tsv"), UTF_8).contains("NOV1\t0.49999\tyes\tyes"));
        String summary = Files.readString(dir.resolve("summary.tsv"), UTF_8);
        assertTrue(summary.contains("output_rows\t2\n"));
        assertTrue(summary.contains("rounding_changes\t1\n"));
        String warnings = Files.readString(dir.resolve("WARNINGS.md"), UTF_8);
        for (String phrase : List.of("retained families only", "exactly 0.5", "four decimals")) {
            assertTrue(warnings.contains(phrase), phrase);
            assertTrue(bytes.toString(UTF_8).contains(phrase), phrase);
        }
        String manifest = Files.readString(dir.resolve("manifest.yaml"), UTF_8);
        for (Path p : List.of(stats, dir.resolve("families.tsv"), dir.resolve("WARNINGS.md")))
            assertTrue(manifest.contains(FollowupSupport.hash(p)), p.toString());
    }

    @ParameterizedTest
    @CsvSource({"screen, --stats", "summarize, --json"})
    void missingDataSkipsWithActionableWarnings(String mode, String option) throws IOException {
        Path dir = root.resolve("skipped");
        var console = invoke(3, mode, option, root.resolve("missing").toString(), "--out", dir.toString());
        diagnosticsOnly(dir, console, 3);
        assertTrue(console.err().contains(option));
    }

    private Console busted(int code, Path dir, String option, String value) throws IOException {
        Path dna = file("input.fa", ">a\nATGGCT\n>b\nATGGCA\n>c\nATGGCC\n");
        Path tree = file("tree.nwk", "(a:0.01,b:0.02,c:0.03);\n");
        return invoke(code, "busted", "--alignment", dna.toString(), "--tree", tree.toString(),
                "--runtime", root.resolve("absent").toString(), option, value, "--out", dir.toString());
    }

    @Test void missingRuntimeSkipsAndSuggestsInstallerWithoutCreatingIt() throws IOException {
        Path dir = root.resolve("no-runtime");
        var console = busted(3, dir, "--tree-origin", "protein");
        diagnosticsOnly(dir, console, 3);
        assertTrue(Files.readString(dir.resolve("WARNINGS.md"), UTF_8).contains("install.py"));
        assertFalse(Files.exists(root.resolve("absent")));
    }

    @ParameterizedTest
    @CsvSource({"--seed, 0", "--seed, 2147483648", "--timeout-seconds, 0",
            "--timeout-seconds, 604801", "--tree-origin, automatic"})
    void invalidOptionsFailBeforeRuntimeLookup(String option, String value) throws IOException {
        Path dir = root.resolve("invalid");
        var console = busted(2, dir, option, value);
        diagnosticsOnly(dir, console, 2);
    }

    @Test void lateTableFailurePublishesOnlyDiagnostics() throws IOException {
        Path stats = file("bad.tsv", "code\tdnds\nA\t0.25\nB\tNA\n");
        Path dir = root.resolve("bad-table");
        var console = invoke(2, "screen", "--stats", stats.toString(), "--out", dir.toString());
        diagnosticsOnly(dir, console, 2);
        assertTrue(console.err().contains("line 3"));
    }

    @Test void partialFitDoesNotBecomeAnEstimate() throws IOException {
        Path json = file("partial.json", "{\"fits\":{}}");
        Path dir = root.resolve("bad-fit");
        var console = invoke(2, "summarize", "--json", json.toString(), "--out", dir.toString());
        diagnosticsOnly(dir, console, 2);
    }

    @Test void rejectsMisplacedAndDuplicateOptionsBeforeCreatingOutput() {
        Path dir = root.resolve("prohibited");
        invoke(2, "screen", "--stats", "a", "--seed", "4", "--out", dir.toString());
        invoke(2, "summarize", "--json", "a", "--json", "b", "--out", dir.toString());
        invoke(2, "busted", "--alignment", "a", "--tree", "b", "--out", dir.toString());
        assertFalse(Files.exists(dir));
    }

    @Test void existingOutputIsNeverReplaced() throws IOException {
        Path stats = file("stats.tsv", "code\tdnds\nA\t0.25\n");
        Path dir = Files.createDirectory(root.resolve("existing"));
        Path keep = Files.writeString(dir.resolve("families.tsv"), "prior\n", UTF_8);
        var console = invoke(2, "screen", "--stats", stats.toString(), "--out", dir.toString());
        assertTrue(console.err().contains("FAIL2"));
        assertEquals("prior\n", Files.readString(keep, UTF_8));
        try (var files = Files.list(dir)) {
            assertEquals(List.of(keep), files.toList());
        }
    }
}
