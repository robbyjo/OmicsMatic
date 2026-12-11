/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;
import java.util.Properties;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class FragPipeOriginalTest {
    @TempDir Path root;
    private final boolean windows = System.getProperty("os.name").toLowerCase(Locale.ROOT).startsWith("windows");
    private static final String FLAGS = "--headless --workflow FILE --manifest FILE --workdir DIR --dry-run "
            + "--threads N --ram N --config-msfragger FILE --config-python PATH";
    private static final String REPORT = "Protein\tProtein ID\tIndistinguishable Proteins\tcontrol Spectral Count\nsp|A|P\tA\t\t1\n";
    private static final String DRY = "It's a dry-run, not running the commands.";
    private static final String DONE = "=================================ALL JOBS DONE IN 0.1 MINUTES======================";

    private Path runtime(String outcome) throws Exception {
        Path bin = Files.createDirectories(root.resolve("fragpipe installation (fixture)"));
        Path executable = bin.resolve(outcome + (windows ? ".cmd" : ".sh"));
        String message = switch (outcome) {
            case "skip18" -> "Looks like MSFragger was not configured.";
            case "skip24" -> "ERROR - MSFragger path or version does not exist.";
            case "plan" -> DRY;
            case "no-proof" -> "Done";
            default -> DONE;
        };
        boolean report = outcome.equals("lfq") || outcome.equals("partial");
        boolean empty = outcome.equals("empty");
        String header = REPORT.split("\n")[0], data = REPORT.split("\n")[1];
        int code = outcome.startsWith("skip") || outcome.equals("partial") ? 1 : 0;
        String script;
        if (windows) {
            script = "@echo off\r\nif \"%~1\"==\"--help\" (\r\n echo " + FLAGS + "\r\n exit /b 1\r\n)\r\n"
                    + "if not \"%~1\"==\"--headless\" exit /b 8\r\nif not exist \"%~3\" exit /b 9\r\n"
                    + "if not exist \"%~5\" exit /b 9\r\nif not exist \"%~7\" exit /b 9\r\n"
                    + (report || empty ? ">combined_protein.tsv echo " + header + "\r\n" : "")
                    + (report ? ">>combined_protein.tsv echo " + data.replace("|", "^|") + "\r\n" : "")
                    + "echo " + message + "\r\nexit /b " + code + "\r\n";
        } else {
            script = "#!/bin/sh\nif [ \"$1\" = --help ]; then echo '" + FLAGS + "'; exit 1; fi\n"
                    + "[ \"$1\" = --headless ] && [ -f \"$3\" ] && [ -f \"$5\" ] && [ -d \"$7\" ] || exit 9\n"
                    + (report || empty ? "printf '%s\\n' '" + header + "' > combined_protein.tsv\n" : "")
                    + (report ? "printf '%s\\n' '" + data + "' >> combined_protein.tsv\n" : "")
                    + "printf '%s\\n' \"" + message + "\"\nexit " + code + "\n";
        }
        Files.writeString(executable, script);
        if (!windows) assertTrue(executable.toFile().setExecutable(true));
        return executable;
    }

    private String[] inputs(String name, Path exe, String... extra) throws Exception {
        var folder = Files.createDirectories(root.resolve("source files"));
        Files.writeString(folder.resolve("run 01.mzML"), "test input");
        Files.writeString(folder.resolve("human.fasta"), ">protein one\nAC\nDE\n");
        Files.writeString(folder.resolve("workflow"), "msfragger.run-msfragger=true\nunchanged.setting=some value\n");
        Files.writeString(folder.resolve("manifest"), "# manifest\nrun 01.mzML\tGroup A\t1\tDDA\n");
        var args = new ArrayList<>(List.of("--executable", exe.toString(), "--workflow", folder.resolve("workflow").toString(),
                "--manifest", folder.resolve("manifest").toString(), "--fasta", folder.resolve("human.fasta").toString(),
                "--out", root.resolve(name).toString(), "--timeout-seconds", "45"));
        args.addAll(Arrays.asList(extra));
        return args.toArray(String[]::new);
    }

    private int run(String operation, String[] args) {
        var sink = new PrintStream(new ByteArrayOutputStream());
        return FragPipeOriginal.run(operation, args, sink, sink);
    }

    @Test void preservesSpaceContainingPathsAndOriginalSettings() throws Exception {
        assertEquals(0, run("run-original", inputs("actual", runtime("lfq"))));
        Path output = root.resolve("actual");
        assertTrue(Files.readString(output.resolve("manifest.yaml")).contains("upstream-protein-report"));
        assertTrue(Files.isRegularFile(output.resolve("results/combined_protein.tsv")));
        assertTrue(Files.readString(output.resolve("inputs/spectra.fp-manifest")).startsWith(
                root.resolve("source files/run 01.mzML").toString() + "\tGroup A\t1\tDDA"));
        var props = new Properties();
        try (var reader = Files.newBufferedReader(output.resolve("inputs/effective.workflow"))) { props.load(reader); }
        assertEquals("some value", props.getProperty("unchanged.setting"));
        assertEquals(root.resolve("source files/human.fasta").toString(), props.getProperty("database.db-path"));
        assertFalse(Files.readString(root.resolve("source files/workflow")).contains("database.db-path"));
        assertFalse(Files.readString(root.resolve("source files/manifest")).contains(root.toString()));
    }

    @Test void requiresOriginalTerminalStateAndSeparatesPlanFromExecution() throws Exception {
        assertEquals(0, run("dry-run-original", inputs("plan", runtime("plan"))));
        assertTrue(Files.readString(root.resolve("plan/manifest.yaml")).contains("upstream-command-plan"));
        assertFalse(Files.exists(root.resolve("plan/results/combined_protein.tsv")));
        assertEquals(2, run("run-original", inputs("false-run", runtime("plan"))));
        assertEquals(2, run("dry-run-original", inputs("false-plan", runtime("lfq"))));
        assertEquals(2, run("run-original", inputs("unproven", runtime("no-proof"))));
        assertEquals(2, run("run-original", inputs("header-only", runtime("empty"))));
        assertTrue(Files.exists(root.resolve("header-only/incomplete-results/combined_protein.tsv")));
        assertFalse(Files.exists(root.resolve("header-only/results")));
    }

    @Test void preservesFailedJobDiagnosticsAndSkipsMissingPrivateTools() throws Exception {
        for (var edition : List.of("skip18", "skip24")) {
            assertEquals(3, run("run-original", inputs(edition, runtime(edition))));
            assertTrue(Files.readString(root.resolve(edition + "/WARNINGS.md")).contains("licensed MSFragger"));
            assertTrue(Files.exists(root.resolve(edition + "/original.log")));
        }
        assertEquals(2, run("run-original", inputs("failed", runtime("partial"))));
        assertTrue(Files.exists(root.resolve("failed/incomplete-results/combined_protein.tsv")));
        assertFalse(Files.exists(root.resolve("failed/results")));
        assertEquals(3, run("run-original", inputs("missing-launcher", root.resolve("missing"))));
    }

    @Test void validatesActualFastaManifestAndEditionSwitches() throws Exception {
        Path exe = runtime("lfq");
        String[] args = inputs("invalid-fasta", exe);
        Files.writeString(root.resolve("source files/human.fasta"), "MTD\tmetadata\n");
        assertEquals(2, run("run-original", args));
        assertTrue(Files.readString(root.resolve("invalid-fasta/WARNINGS.md")).contains("Invalid protein FASTA"));
        args = inputs("missing-spectrum", exe);
        Files.writeString(root.resolve("source files/manifest"), "missing.raw\tgroup\t1\tDDA\n");
        assertEquals(3, run("run-original", args));
        args = inputs("bad-experiment", exe);
        Files.writeString(root.resolve("source files/manifest"), "run 01.mzML\t../outside\t1\tDDA\n");
        assertEquals(2, run("run-original", args));
        assertEquals(2, run("run-original", inputs("wrong-edition", exe, "--config-tools-folder", root.toString())));
        assertTrue(Files.readString(root.resolve("wrong-edition/WARNINGS.md")).contains("unsupported"));
    }
}
