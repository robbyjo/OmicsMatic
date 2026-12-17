/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.jlinalg.cli.BorutaPlan.sample;
import static org.jlinalg.cli.BorutaPlan.supplied;
import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BorutaPlanTest {
    @TempDir Path tmp;
    private static final List<String> IDS = List.of("a", "b", "c", "u", "v", "w");
    private static final int[] Y = {1, 1, 1, 0, 0, 0};
    private static final String HEADER = "iteration\tid\n";
    private static final String FIRST = "1\ta\n1\tb\n1\tu\n1\tv\n";

    @Test void oddHalfSplitKeepsSelectedPositivesFixedAcrossNineDraws() throws IOException {
        int[] y = {0, 1, 0, 1, 1, 0, 1, 0, 0, 0, 1, 1, 0, 1, 0};
        int[] before = y.clone();
        var plan = sample(y, 9, 42, false);
        assertEquals(9, plan.size());
        var selected = new HashSet<Integer>();
        var samples = new HashSet<String>();
        for (int[] rows : plan) {
            assertEquals(6, rows.length);
            for (int i = 1; i < rows.length; i++) assertTrue(rows[i] > rows[i - 1]);
            assertEquals(3, Arrays.stream(rows).filter(i -> y[i] == 1).count());
            for (int i : rows) if (y[i] == 1) selected.add(i);
            samples.add(Arrays.toString(rows));
        }
        assertEquals(3, selected.size(), "The four held-back positives must never enter selection");
        assertTrue(samples.size() > 1);
        assertArrayEquals(before, y);
    }

    @Test void seedReplaysAllMembershipsAndShorterPlansArePrefixes() throws IOException {
        int[] y = {1, 1, 1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0};
        var first = sample(y, 100, Long.MIN_VALUE, false);
        var second = sample(y, 100, Long.MIN_VALUE, false);
        var prefix = sample(y, 4, Long.MIN_VALUE, false);
        var other = sample(y, 100, Long.MAX_VALUE, false);
        for (int i = 0; i < first.size(); i++) {
            assertArrayEquals(first.get(i), second.get(i));
            if (i < 4) assertArrayEquals(first.get(i), prefix.get(i));
        }
        assertFalse(Arrays.deepEquals(first.toArray(), other.toArray()));
    }

    @Test void preselectedUsesEveryPositiveAndAllowsControlsAcrossIterations() throws IOException {
        int[] y = {0, 1, 0, 1};
        var plan = sample(y, 2, 4, true);
        assertArrayEquals(new int[]{0, 1, 2, 3}, plan.get(0));
        assertArrayEquals(plan.get(0), plan.get(1));
        assertNotSame(plan.get(0), plan.get(1));
        var half = sample(new int[]{1, 1, 1, 1, 0, 0}, 1, 4, false);
        assertEquals(4, half.get(0).length);
    }

    @Test void rejectsIneligibleDrawsBeforeAllocation() {
        for (int repeats : new int[]{0, -1, 101, Integer.MAX_VALUE})
            assertThrows(IOException.class, () -> sample(Y, repeats, 0, true));
        for (int[] y : List.of(new int[0], new int[]{1, 1, 1, 0, 0}, new int[]{0, 1, 0, 1, 2, 1, 1},
                new int[]{1, 1, 1, 1, -1, 0, 0}, new int[]{1, 1, 1, 1, 0}))
            assertThrows(IOException.class, () -> sample(y, 1, 0, false));
        assertThrows(IOException.class, () -> sample(new int[]{1, 0, 0}, 1, 0, true));
        assertThrows(IOException.class, () -> sample(new int[]{1, 1, 1, 0, 0}, 1, 0, true));
        int[] large = new int[100_002];
        Arrays.fill(large, 0, 50_001, 1);
        assertThrows(IOException.class, () -> sample(large, 100, 1, true));
    }

    private Path table(String text) throws IOException {
        return Files.writeString(tmp.resolve("matched.tsv"), text);
    }

    @Test void explicitCohortsAreSortedByIterationThenOriginalRow() throws IOException {
        String body = "2\tw\n1\tb\n1\tv\n2\ta\n1\ta\n2\tu\n2\tb\n1\tu\n";
        var plan = supplied(table(HEADER + body), IDS, Y);
        assertEquals(2, plan.size());
        assertArrayEquals(new int[]{0, 1, 3, 4}, plan.get(0));
        assertArrayEquals(new int[]{0, 1, 3, 5}, plan.get(1));
    }

    @Test void compressedMembershipPreservesWhitespaceAndUnicodeIds() throws IOException {
        var file = tmp.resolve("matched.tsv.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(file))) {
            stream.write((HEADER + "1\tα\n1\tα \n1\t\" c\"\n1\td\n").getBytes(StandardCharsets.UTF_8));
        }
        var plan = supplied(file, List.of("α", "α ", " c", "d", "e", "f"), new int[]{0, 1, 0, 1, 0, 1});
        assertArrayEquals(new int[]{0, 1, 2, 3}, plan.get(0));
    }

    @Test void rejectsUnbalancedUnknownRepeatedAndChangingMembers() {
        for (String body : List.of("", "1\ta\n1\tu\n", "1\ta\n1\tb\n1\tv\n", FIRST.replace("b", "z"),
                FIRST.replace("b", "a"), FIRST.replace("v", "u"), FIRST + "2\ta\n2\tc\n2\tv\n2\tw\n",
                FIRST + "2\ta\n2\tb\n2\tc\n2\tu\n2\tv\n2\tw\n", FIRST.replace("1", "2"),
                FIRST + FIRST.replace("1", "3")))
            assertThrows(IOException.class, () -> supplied(table(HEADER + body), IDS, Y), body);
    }

    @Test void rejectsInvalidHeadersFieldsAndReferenceRows() throws IOException {
        for (String header : List.of("id\titeration\n", "iteration\tid\tother\n", "iteration\tsample\n", "iteration \tid\n"))
            assertThrows(IOException.class, () -> supplied(table(header + FIRST), IDS, Y));
        for (String extra : List.of("\n", "1\n", "1\tc\textra\n", "0\tc\n", "101\tc\n", "x\tc\n", "1.0\tc\n"))
            assertThrows(IOException.class, () -> supplied(table(HEADER + FIRST + extra), IDS, Y));
        var path = table(HEADER + FIRST);
        assertThrows(IOException.class, () -> supplied(path, IDS.subList(0, 5), Y));
        assertThrows(IOException.class, () -> supplied(path, List.of("a", "b", "a", "u", "v", "w"), Y));
        assertThrows(IOException.class, () -> supplied(path, IDS, new int[]{1, 1, 2, 0, 0, 0}));
    }
}
