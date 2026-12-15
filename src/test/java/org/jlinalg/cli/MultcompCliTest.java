/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MultcompCliTest {
    @TempDir Path temp;
    private final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private int run(String... request) {
        var args = new ArrayList<>(List.of("multcomp"));
        args.addAll(Arrays.asList(request));
        args.add("--no-log");
        try (var stream = new PrintStream(messages, true, StandardCharsets.UTF_8)) {
            return JLinAlgCli.run(args.toArray(String[]::new), stream, stream);
        }
    }

    private void assertNoEstimates(String destination, int code, String diagnostic) throws Exception {
        var output = temp.resolve(destination);
        assertTrue(messages.toString(StandardCharsets.UTF_8).contains(diagnostic));
        assertTrue(Files.readString(output.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains(diagnostic));
        assertFalse(Files.exists(output.resolve("comparisons.tsv")));
        assertFalse(Files.exists(output.resolve("runtime.json")));
    }

    @Test void helpListsBothOriginalAnalyses() {
        assertEquals(0, run("--help"));
        assertTrue(messages.toString(StandardCharsets.UTF_8).contains("dunnett-original"));
        assertTrue(messages.toString(StandardCharsets.UTF_8).contains("glht-original"));
    }

    @Test void malformedDunnettInputFailsBeforeRunningR() throws Exception {
        Path data = temp.resolve("data.tsv");
        Files.writeString(data, "response\tother\n2\ta\n");
        assertEquals(2, run("dunnett-original", "--input", data.toString(), "--response", "response",
                "--group", "group", "--control", "a", "--rscript", temp.resolve("absent-r").toString(),
                "--out", temp.resolve("bad").toString()));
        assertNoEstimates("bad", 2, "unique column names");
    }

    @Test void absentOriginalRuntimeSkipsWithActionableDiagnostic() throws Exception {
        Path data = temp.resolve("data.tsv");
        Files.writeString(data, "response\tgroup\n2\ta\n3\tb\n");
        assertEquals(3, run("dunnett-original", "--input", data.toString(), "--response", "response",
                "--group", "group", "--control", "a", "--rscript", temp.resolve("absent-r").toString(),
                "--out", temp.resolve("skipped").toString()));
        assertNoEstimates("skipped", 3, "Supply an installed executable");
    }

    @Test void missingContrastFileSkipsBeforeLaunchingR() throws Exception {
        Path coef = temp.resolve("coef.tsv"), cov = temp.resolve("cov.tsv");
        Files.writeString(coef, "term\testimate\nx\t1\n");
        Files.writeString(cov, "row\tcolumn\tcovariance\nx\tx\t1\n");
        assertEquals(3, run("glht-original", "--coefficients", coef.toString(), "--covariance", cov.toString(),
                "--contrasts", temp.resolve("missing.tsv").toString(), "--out", temp.resolve("missing").toString()));
        assertNoEstimates("missing", 3, "Restore the required local file");
    }

    @Test void invalidConfidenceAndDegreesOfFreedomFailBeforeAnalysis() throws Exception {
        assertEquals(2, run("glht-original", "--df", "-1", "--out", temp.resolve("bad-df").toString()));
        assertNoEstimates("bad-df", 2, "df must be in");
        messages.reset();
        assertEquals(2, run("dunnett-original", "--confidence", "1", "--out", temp.resolve("bad-ci").toString()));
        assertNoEstimates("bad-ci", 2, "--confidence strictly between");
    }
}
