/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ScipyStatsTestCliTest {
    @TempDir Path temp;

    @Test void bundledWorkerAndHelpDescribePairingAndTests() throws Exception {
        try (var stream = ScipyStatsTest.class.getResourceAsStream("/org/jlinalg/scipy/group_tests.py")) {
            assertNotNull(stream);
            assertTrue(new String(stream.readAllBytes(), StandardCharsets.UTF_8).contains("stats"));
        }
        var bytes = new ByteArrayOutputStream();
        try (var console = new PrintStream(bytes, true, StandardCharsets.UTF_8)) {
            assertEquals(0, ScipyStatsTest.run(new String[]{"test", "--help"}, console, console));
        }
        String help = bytes.toString(StandardCharsets.UTF_8);
        assertTrue(help.contains("Paired tests match sample IDs"));
        assertTrue(help.contains("wilcoxon"));
    }

    @Test void unavailableInputProducesActionableSkip() throws Exception {
        Path dir = temp.resolve("missing");
        int status = ScipyStatsTest.run(new String[]{"test","--method","levene","--input",temp.resolve("absent.tsv").toString(),
                "--groups","A,B","--out",dir.toString()}, System.out, System.err);
        assertEquals(3, status);
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("SKIP3. Supply a readable --input"));
        assertFalse(Files.exists(dir.resolve("tests.tsv")));
    }

    @Test void absentInterpreterAndInvalidReferenceHaveDistinctOutcomes() throws Exception {
        Path input = temp.resolve("measurements.tsv");
        Files.writeString(input, "feature\tgroup\tsample\tvalue\nx\tA\t01\t3\n");
        Path missing = temp.resolve("runtime-skip");
        String[] args = {"test","--method","mannwhitneyu","--input",input.toString(),"--groups","A,B",
                "--out",missing.toString(),"--reference-version","1.8.0","--python",temp.resolve("absent-python").toString()};
        assertEquals(3, ScipyStatsTest.run(args, System.out, System.err));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("scipy==1.8.0"));
        args[8] = temp.resolve("invalid").toString();
        args[10] = "9.9.9";
        assertEquals(2, ScipyStatsTest.run(args, System.out, System.err));
        assertFalse(Files.exists(temp.resolve("invalid/tests.tsv")));
    }
}
