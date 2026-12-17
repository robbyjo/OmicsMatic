/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class ScampCliTest {
    @TempDir Path dir;
    private static final String HEADER = "fly\tminute\tactivity\n";

    private static String record(String id, int[] counts) {
        var text = new StringBuilder();
        for (int i = 0; i < counts.length; i++) {
            text.append(id).append('\t').append(i + 1).append('\t').append(counts[i]).append('\n');
        }
        return text.toString();
    }

    private static int[] active(int days) {
        int[] a = new int[1440 * days];
        Arrays.fill(a, 1);
        return a;
    }

    private Path run(String data, int code, String... options) throws IOException {
        Path file = dir.resolve("counts.tsv"), dest = dir.resolve("product");
        if (data != null) Files.writeString(file, HEADER + data);
        var args = new ArrayList<>(List.of("sleep", "--activity", file.toString(), "--out", dest.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log, true, UTF_8)) {
            assertEquals(code, ScampCli.run(args.toArray(String[]::new), stream, stream), log.toString(UTF_8));
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            assertTrue(log.toString(UTF_8).contains(code == 3 ? "SKIP3" : "FAIL2"));
            for (String s : List.of("periods", "half-hour", "averages")) assertFalse(Files.exists(dest.resolve(s + ".tsv")));
        }
        return dest;
    }

    private static double value(Path dir, String name, int row, String column) throws IOException {
        var lines = Files.readAllLines(dir.resolve(name + ".tsv"));
        int index = List.of(lines.get(0).split("\t")).indexOf(column);
        assertTrue(index >= 0);
        return Double.parseDouble(lines.get(row).split("\t")[index]);
    }

    @Test void includesAllFiveMinutesAndExcludesShortPauses() throws IOException {
        int[] a = active(1);
        Arrays.fill(a, 0, 4, 0);
        Arrays.fill(a, 28, 33, 0);
        Arrays.fill(a, 40, 46, 0);
        Path p = run(record("A", a), 0, "--days", "1");
        assertEquals(2, value(p, "half-hour", 1, "s30"));
        assertEquals(9, value(p, "half-hour", 2, "s30"));
        assertEquals(11, value(p, "periods", 1, "stdur"));
        assertEquals(2, value(p, "periods", 1, "sfreq"));
        assertEquals(5.5, value(p, "periods", 1, "smedian"));
        assertEquals(29, value(p, "periods", 1, "latency"));
        assertEquals(705.0 / 709, value(p, "periods", 1, "oamean"));
    }

    @Test void countsBoutsWhereTheyStartButApportionsMinutes() throws IOException {
        int[] a = active(2);
        Arrays.fill(a, 718, 724, 0);
        Arrays.fill(a, 1437, 1442, 0);
        Arrays.fill(a, 2875, 2880, 0);
        Path p = run(record("A", a), 0, "--days", "2");
        assertEquals(2, value(p, "periods", 1, "stdur"));
        assertEquals(6, value(p, "periods", 1, "smeandur"));
        assertEquals(7, value(p, "periods", 2, "stdur"));
        assertEquals(1, value(p, "periods", 2, "sfreq"));
        assertEquals(5, value(p, "periods", 2, "smeandur"));
        assertEquals(2, value(p, "periods", 4, "stdur"));
        assertEquals(0, value(p, "periods", 4, "sfreq"));
        assertEquals(1, value(p, "periods", 4, "latency"));
        assertEquals(5, value(p, "periods", 5, "smax"));
    }

    @Test void studyAverageGivesDaysEqualWeightIncludingNoStartBins() throws IOException {
        int[] a = active(4);
        Arrays.fill(a, 800, 810, 0);
        Arrays.fill(a, 820, 830, 0);
        Arrays.fill(a, 2300, 2320, 0);
        Path p = run(record("A", a), 0);
        assertEquals(7.5, value(p, "averages", 2, "smeandur"));
        assertEquals(.75, value(p, "averages", 2, "sfreq"));
        assertEquals(10, value(p, "averages", 2, "stdur"));
        assertEquals(193, Files.readAllLines(p.resolve("half-hour.tsv")).size());
    }

    @Test void allSilentAndAllActiveStaySeparateAndWarn() throws IOException {
        Path p = run(record("A", new int[1440]) + record("B", active(1)), 0, "--days", "1");
        assertEquals(1440, value(p, "periods", 1, "smax"));
        assertEquals(0, value(p, "periods", 2, "smax"));
        assertTrue(Double.isNaN(value(p, "averages", 3, "namean")));
        assertEquals(0, value(p, "averages", 3, "oamean"));
        assertEquals(1440, value(p, "periods", 6, "latency"));
        assertEquals(1, value(p, "periods", 6, "MeanWakeningsDur"));
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("zero activity"));
    }

    @Test void rawTransitionsDoNotCrossBinBoundaries() throws IOException {
        int[] a = active(1);
        a[1] = a[29] = 0;
        Path p = run(record("X", a), 0, "--days", "1");
        assertEquals(0, value(p, "half-hour", 1, "s30"));
        assertEquals(2.0 / 28, value(p, "half-hour", 1, "Pdoze30"));
        assertEquals(1, value(p, "half-hour", 1, "Pwake30"));
        assertTrue(Double.isNaN(value(p, "half-hour", 2, "Pwake30")));
    }

    @Test void missingInputSkips() throws IOException { run(null, 3); }
    @Test void missingMinuteFails() throws IOException { run("A\t1\t0\nA\t3\t1\n", 2); }
    @Test void negativeCountFails() throws IOException { run("A\t1\t-1\n", 2); }
    @Test void incompleteLastRecordDoesNotPublishAnyTables() throws IOException {
        run(record("A", active(1)) + "B\t1\t0\n", 2, "--days", "1");
    }
    @Test void repeatedFlyFails() throws IOException {
        run(record("A", active(1)) + record("B", active(1)) + "A\t1\t0\n", 2, "--days", "1");
    }
}
