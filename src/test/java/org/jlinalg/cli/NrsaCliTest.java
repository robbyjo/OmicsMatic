/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class NrsaCliTest {
    @TempDir Path root;

    private Path file(String name, String body) throws IOException {
        return Files.writeString(root.resolve(name), body);
    }

    private Path run(int expected, String... args) throws IOException {
        Path dir = root.resolve("out");
        var command = new ArrayList<>(List.of(args));
        command.add("--out");
        command.add(dir.toString());
        var capture = new ByteArrayOutputStream();
        try (var log = new PrintStream(capture)) {
            assertEquals(expected, NrsaCli.run(command.toArray(String[]::new), log, log), capture.toString());
        }
        assertTrue(Files.readString(dir.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        if (expected != 0) {
            assertTrue(capture.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"));
            assertFalse(Files.exists(dir.resolve("gb_change.tsv")));
            assertFalse(Files.exists(dir.resolve("first_change.tsv")));
        }
        return dir;
    }

    private Path times(int expected, String one, String four, String twelve) throws IOException {
        String head = "gene\tpadj\tlog2FoldChange\n";
        return run(expected, "first-change", "--hour1", file("early", head + one).toString(),
                "--hour4", file("middle", head + four).toString(), "--hour12", file("late", head + twelve).toString());
    }

    @Test void strictCutoffs() {
        assertEquals("increase", new NrsaCli.Change(.049, 1).call(.05));
        assertEquals("no", new NrsaCli.Change(.05, -1).call(.05));
        assertEquals("decrease", new NrsaCli.Change(.05, -1).call(.10));
        assertEquals("no", new NrsaCli.Change(.10, 1).call(.10));
        assertEquals("NA", new NrsaCli.Change(Double.NaN, 1).call(.10));
    }

    @Test void firstObservedHitUsesIdentityAndRecordsMissingness() throws Exception {
        Path dir = times(0, "a\t.10\t1\nb\tNA\tNA\nc\t0\t1\nd\tNA\t2\ne\t.7\t1\n",
                "b\t.02\t2\na\t.09\t-2\nd\t.8\t0\nc\t.04\t-2\ne\t1\t0\n",
                "c\t0\t-1\nb\t.5\t1\na\t0\t2\ne\t1\t0\nd\t1\t1\n");
        var rows = Files.readAllLines(dir.resolve("first_change.tsv"));
        assertTrue(rows.get(1).startsWith("a\t4\tdecrease\tfalse"));
        assertTrue(rows.get(2).startsWith("b\t4\tincrease\ttrue"));
        assertTrue(rows.get(3).startsWith("c\t1\tincrease\tfalse"));
        assertTrue(rows.get(4).startsWith("d\tNA\tunresolved\ttrue"));
        assertTrue(rows.get(5).startsWith("e\tNA\tnone\tfalse"));
        var timing = Files.readAllLines(dir.resolve("timing.tsv"));
        assertEquals("4\t2\t1\t1\t1\t0.6666666666666666\t0.5\t0.5", timing.get(2));
        assertEquals("12\t0\t0\t0\t0\t0.0\tNA\tNA", timing.get(3));
    }

    @Test void noHitsHaveUndefinedProportions() throws Exception {
        String tsv = "a\t.1\t0\n";
        Path dir = times(0, tsv, tsv, tsv);
        assertEquals("1\t0\t0\t0\t0\tNA\tNA\tNA", Files.readAllLines(dir.resolve("timing.tsv")).get(1));
    }

    @Test void unmatchedGenesFail() throws Exception {
        times(2, "a\t.3\t1\n", "b\t.2\t1\n", "a\t.9\t-1\n");
    }

    @Test void duplicateGenesFail() throws Exception {
        times(2, "a\t.3\t1\na\t.3\t1\n", "a\t.2\t1\n", "a\t.9\t-1\n");
    }

    @Test void signedEffectRequiredForHit() throws Exception {
        times(2, "a\t.03\t0\n", "a\t.2\t1\n", "a\t.9\t-1\n");
    }

    @Test void probabilityMustBeInRange() throws Exception {
        times(2, "a\t1.2\t1\n", "a\t.2\t1\n", "a\t.9\t-1\n");
    }

    @Test void missingFileSkips() throws Exception {
        run(3, "compare", "--input", root.resolve("missing").toString());
    }

    private Path compare(int code, String groups) throws Exception {
        return run(code, "compare", "--input", file("counts", "gene\ts1\ts2\ts3\ts4\na\t1\t2\t3\t4\n").toString(),
                "--samples", file("samples", "sample\tcondition\n" + groups).toString(),
                "--rscript", root.resolve("absent").toString(), "--r-libraries", root.toString());
    }

    @Test void noReplicatesFail() throws Exception {
        compare(2, "s1\tcontrol\ns2\ttest\ns3\ttest\ns4\ttest\n");
    }

    @Test void missingRuntimeSkips() throws Exception {
        Path dir = compare(3, "s1\tcontrol\ns2\tcontrol\ns3\ttest\ns4\ttest\n");
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("DESeq2 1.52.0"));
    }
}
