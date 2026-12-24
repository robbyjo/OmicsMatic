/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Pattern;

import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class VinaCliTest {
    @TempDir Path root;
    private Path inputs, executable, out;

    @BeforeEach void paths() {
        inputs = root.resolve("reference inputs");
        executable = root.resolve("dummy-vina");
        out = root.resolve("new output");
    }

    private List<String> options(String... extra) {
        var args = new ArrayList<>(List.of("p006", "--inputs", inputs.toString(),
                "--executable", executable.toString(), "--out", out.toString()));
        args.addAll(List.of(extra));
        return args;
    }

    private static String invoke(int expected, List<String> args) {
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log, true, UTF_8)) {
            int code = VinaCli.run(args.toArray(String[]::new), console, console);
            assertEquals(expected, code, () -> log.toString(UTF_8));
        }
        return log.toString(UTF_8);
    }

    private String checkStatus(int exit) throws IOException {
        String status = Files.readString(out.resolve("analysis-status.json"));
        assertTrue(Pattern.compile("\"exit_code\"\\s*:\\s*" + exit + "\\s*[,}]")
                .matcher(status).find(), status);
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains(exit == 3 ? "SKIP3" : "FAIL2"), warnings);
        assertFalse(Files.exists(out.resolve("poses.tsv")));
        assertFalse(Files.exists(out.resolve("poses.pdbqt")));
        return warnings;
    }

    @Test void helpNamesTheStudyAndRelease() {
        String help = invoke(0, List.of("--help"));
        assertTrue(help.contains("P006"), help);
        assertTrue(help.contains("1.1.2"), help);
    }

    @Test void requiresAnOperationBeforeTheOptions() {
        var args = options();
        args.remove(0);
        invoke(2, args);
    }

    @Test void refusesOtherOperations() {
        var args = options();
        args.set(0, "unknown");
        invoke(2, args);
    }

    @Test void refusesUnknownOptions() {
        invoke(2, options("--unknown", "value"));
    }

    @Test void refusesTrailingArguments() {
        invoke(2, options("unused"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"--inputs", "--executable", "--out"})
    void requiresAllPathOptions(String option) {
        var args = options();
        int index = args.indexOf(option);
        args.subList(index, index + 2).clear();
        invoke(2, args);
    }

    @ParameterizedTest
    @ValueSource(strings = {"--inputs", "--executable", "--out", "--timeout"})
    void refusesRepeatedOptionsEvenWithIdenticalValues(String option) {
        var args = options("--timeout", "5");
        String value = args.get(args.indexOf(option) + 1);
        args.addAll(List.of(option, value));
        invoke(2, args);
    }

    @ParameterizedTest
    @ValueSource(strings = {"--inputs", "--executable", "--out", "--timeout"})
    void rejectsAnOptionWithoutItsValue(String option) {
        var args = options("--timeout", "5");
        args.remove(args.indexOf(option) + 1);
        invoke(2, args);
    }

    @ParameterizedTest
    @ValueSource(strings = {"0", "-1", "3601", "1.5", "ten", "4294967297"})
    void rejectsInvalidTimeoutBeforeLookingForInputs(String seconds) {
        invoke(2, options("--timeout", seconds));
    }

    @Test void preservesAnExistingOutputDirectory() throws IOException {
        Files.createDirectory(out);
        Path sentinel = Files.writeString(out.resolve("WARNINGS.md"), "previous run\n");
        invoke(2, options());
        assertEquals("previous run\n", Files.readString(sentinel));
        try (var files = Files.list(out)) {
            assertEquals(List.of(sentinel), files.toList());
        }
    }

    @Test void missingDirectoryGivesAnActionableSkip() throws IOException {
        Files.writeString(executable, "dummy\n");
        invoke(3, options());
        String warnings = checkStatus(3);
        assertTrue(Pattern.compile("(?i)restore|supply|provide|prepare|download|install|obtain|check|set |retry")
                .matcher(warnings).find(), warnings);
    }

    @ParameterizedTest
    @ValueSource(strings = {"1", "3600"})
    void acceptsTimeoutEndpointsAndCommonFlags(String seconds) throws IOException {
        invoke(3, options("--timeout", seconds, "--no-log", "--no-config"));
        checkStatus(3);
    }

    private void dummyFiles() throws IOException {
        Files.createDirectory(inputs);
        Files.writeString(inputs.resolve("O75386.pdbqt"), "invalid reference\n");
        Files.writeString(inputs.resolve("9903.pdbqt"), "invalid reference\n");
        Files.writeString(executable, "dummy\n");
    }

    @ParameterizedTest
    @ValueSource(strings = {"O75386.pdbqt", "9903.pdbqt", "dummy-vina"})
    void checksMissingPrerequisitesBeforeChecksums(String missing) throws IOException {
        dummyFiles();
        Files.delete(missing.equals("dummy-vina") ? executable : inputs.resolve(missing));
        invoke(3, options());
        checkStatus(3);
    }

    @Test void rejectsIncorrectChecksumsWithoutAdmittingPoses() throws IOException {
        dummyFiles();
        invoke(2, options());
        String warnings = checkStatus(2);
        assertTrue(Pattern.compile("(?i)sha-?256|checksum|hash|digest").matcher(warnings).find(), warnings);
    }
}
