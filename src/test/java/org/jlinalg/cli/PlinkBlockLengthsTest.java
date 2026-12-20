/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Random;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PlinkBlockLengthsTest {
    @TempDir Path dir;
    private static final String INPUT = "TARGET\tLENGTH_BP\n";
    private static final String COUNTS = "\tLENGTH_BP\tN\tLESS\tEQUAL\tGREATER\tLE_FRACTION\tGE_FRACTION";
    private static final String HEADER = "BLOCK" + COUNTS;
    private static final String TARGETS = "TARGET" + COUNTS + "\tGT_LE_5PCT\tGE_LE_5PCT";
    private final Map<String,Object> manifest = new LinkedHashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private void write(int[] lengths, String queries) throws IOException {
        Path path = queries == null ? null : Files.writeString(dir.resolve("targets.tsv"), queries);
        PlinkBlockLengths.write(lengths, path, dir, manifest, warnings);
    }

    @Test void keepsReportOrderAndLongBlocksIncludingTies() throws IOException {
        int[] lengths = {100001, 7, 100000, 7, 100001};
        write(lengths, null);
        assertArrayEquals(new int[]{100001, 7, 100000, 7, 100001}, lengths);
        assertEquals(List.of(HEADER,
                "1\t100001\t5\t3\t2\t0\t1.0\t0.4",
                "2\t7\t5\t0\t2\t3\t0.4\t1.0",
                "3\t100000\t5\t2\t1\t2\t0.6\t0.6",
                "4\t7\t5\t0\t2\t3\t0.4\t1.0",
                "5\t100001\t5\t3\t2\t0\t1.0\t0.4"), Files.readAllLines(dir.resolve("lengths.tsv")));
        assertFalse(Files.exists(dir.resolve("target-lengths.tsv")));
        assertEquals(5, manifest.get("length_n"));
        assertEquals(3, manifest.get("length_distinct"));
        assertEquals(2, manifest.get("length_over_100kb"));
        assertEquals(0, manifest.get("length_targets"));
        assertTrue(warnings.isEmpty());
    }

    @Test void comparesBothTailsAtFivePercentWithAndWithoutTies() throws IOException {
        int[] lengths = new int[20];
        Arrays.fill(lengths, 2);
        lengths[0] = 10;
        lengths[9] = 12;
        lengths[17] = 10;
        write(lengths, INPUT + "at\t10\nabove\t13\nmax\t12\nbelow\t1\nbetween\t11\nsame length\t10\n");
        assertEquals(List.of(TARGETS,
                "at\t10\t20\t17\t2\t1\t0.95\t0.15\tTRUE\tFALSE",
                "above\t13\t20\t20\t0\t0\t1.0\t0.0\tTRUE\tTRUE",
                "max\t12\t20\t19\t1\t0\t1.0\t0.05\tTRUE\tTRUE",
                "below\t1\t20\t0\t0\t20\t0.0\t1.0\tFALSE\tFALSE",
                "between\t11\t20\t19\t0\t1\t0.95\t0.05\tTRUE\tTRUE",
                "same length\t10\t20\t17\t2\t1\t0.95\t0.15\tTRUE\tFALSE"),
                Files.readAllLines(dir.resolve("target-lengths.tsv")));
        assertEquals(6, manifest.get("length_targets"));
        assertEquals(2, manifest.get("length_target_tie_sensitive"));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("GT_LE_5PCT") && x.contains("GE_LE_5PCT")));
    }

    @Test void noObservedBlocksHaveNoFractionOrUpperTailDecision() throws IOException {
        write(new int[0], INPUT + "one\t1\n");
        assertEquals(List.of(HEADER), Files.readAllLines(dir.resolve("lengths.tsv")));
        assertEquals(List.of(TARGETS, "one\t1\t0\t0\t0\t0\tNA\tNA\tNA\tNA"),
                Files.readAllLines(dir.resolve("target-lengths.tsv")));
        assertEquals(0, manifest.get("length_distinct"));
        assertEquals(0, manifest.get("length_target_tie_sensitive"));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("No observed blocks")));
    }

    @Test void maximumIntegerAndTiesHaveNoRoundingOrOverflow() throws IOException {
        write(new int[]{Integer.MAX_VALUE, Integer.MAX_VALUE}, INPUT + "max\t2147483647\n");
        assertEquals(List.of(TARGETS, "max\t2147483647\t2\t0\t2\t0\t1.0\t1.0\tTRUE\tFALSE"),
                Files.readAllLines(dir.resolve("target-lengths.tsv")));
    }

    @Test void aSingleBlockIsCountedInBothTails() throws IOException {
        write(new int[]{1}, null);
        assertEquals(List.of(HEADER, "1\t1\t1\t0\t1\t0\t1.0\t1.0"), Files.readAllLines(dir.resolve("lengths.tsv")));
    }

    @Test void checksEveryRankAgainstDirectEnumeration() throws IOException {
        int[] values = new Random(303).ints(311, 1, 18).toArray();
        write(values, null);
        var rows = Files.readAllLines(dir.resolve("lengths.tsv"));
        assertEquals(values.length + 1, rows.size());
        for (int i = 0; i < values.length; i++) {
            int x = values[i], n = values.length;
            long less = Arrays.stream(values).filter(v -> v < x).count();
            long greater = Arrays.stream(values).filter(v -> v > x).count();
            assertEquals((i + 1) + "\t" + x + "\t" + n + "\t" + less + "\t" + (n - less - greater)
                    + "\t" + greater + "\t" + ((n - greater) / (double)n) + "\t" + ((n - less) / (double)n),
                    rows.get(i + 1));
        }
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "TARGET LENGTH_BP\nx 12", "TARGET\tLENGTH\nx\t12", INPUT, INPUT + "\n",
            INPUT + "x", INPUT + "x\t2\textra", INPUT + "\t2", INPUT + " x\t2", INPUT + "x \t2",
            INPUT + "x\t1\nx\t2", INPUT + "x\t0", INPUT + "x\t-1", INPUT + "x\t1.0", INPUT + "x\t1e2",
            INPUT + "x\tNaN", INPUT + "x\t", INPUT + "x\t2147483648", INPUT + "x\t3\nz\t10 "})
    void invalidTargetsLeaveNoReports(String source) {
        assertThrows(IOException.class, () -> write(new int[]{3, 4}, source));
        assertFalse(Files.exists(dir.resolve("lengths.tsv")));
        assertFalse(Files.exists(dir.resolve("target-lengths.tsv")));
        assertTrue(manifest.isEmpty());
    }

    @ParameterizedTest @ValueSource(ints = {0, -1, Integer.MIN_VALUE})
    void rejectsInvalidObservedLengths(int value) {
        assertThrows(IOException.class, () -> write(new int[]{1, value, 200000}, null));
        assertFalse(Files.exists(dir.resolve("lengths.tsv")));
    }

    @ParameterizedTest @ValueSource(strings = {"lengths.tsv", "target-lengths.tsv"})
    void neverOverwritesReports(String name) throws IOException {
        Path existing = Files.writeString(dir.resolve(name), "original");
        assertThrows(IOException.class, () -> write(new int[]{1}, INPUT + "x\t1\n"));
        assertEquals("original", Files.readString(existing));
        assertFalse(Files.exists(dir.resolve(name.equals("lengths.tsv") ? "target-lengths.tsv" : "lengths.tsv")));
    }
}
