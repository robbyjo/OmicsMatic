/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class MummerDeltaTest {
    @TempDir Path dir;
    private static final String HEADER = "reference.fa query.fa\nNUCMER\n";
    private static final String PAIR = ">ref1 q1 100 80\n";
    private static final String FIRST = "1 20 80 61 0 0 0\n0\n";

    private MummerDelta.Summary read(String text) throws IOException {
        Path source = Files.writeString(dir.resolve("calls.delta"), text);
        var summary = MummerDelta.validate(source, Map.of("ref1", 100L, "ref2", 5000000000L), Map.of("q1", 80L));
        assertEquals(text, Files.readString(source));
        return summary;
    }

    @Test void noHitOutput() throws IOException {
        assertEquals(new MummerDelta.Summary(0, 0), read(HEADER));
        assertEquals(new MummerDelta.Summary(0, 0), read("/path/r.fa /path/q.fa\r\nNUCMER\r\n"));
    }

    @Test void countsBlocksAndAlignmentsIndependently() throws IOException {
        String data = HEADER + PAIR + FIRST
                + "80 100 1 21 1 3 0\n0\n"
                + ">ref2\tq1\t5000000000\t80\n4999999991 5000000000 1 10 0 0 0\n0\n";
        assertEquals(new MummerDelta.Summary(3, 2), read(data));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "1 10 1 9 1 1 0\n5\n0\n",
            "1 9 10 1 1 1 0\n-5\n0\n",
            "11 24 41 30 4 4 0\n2\n1\n-4\n2\n0\n",
            "1 10 1 10 2 2 0\n5\n-6\n0\n",
            "1 1 80 80 0 0 0\n0\n"
    })
    void checksGapsInBothOrientations(String record) throws IOException {
        assertEquals(new MummerDelta.Summary(1, 1), read(HEADER + PAIR + record));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "", "reference.fa query.fa\n", "r q\nNUCMER", "r q\nPROMER\n", "r q\nNUCMER\n\n",
            "r\nNUCMER\n", "r q extra\nNUCMER\n", "r\0 q\nNUCMER\n",
            HEADER + PAIR, HEADER + FIRST, HEADER + PAIR + PAIR + FIRST,
            HEADER + PAIR + FIRST + PAIR + FIRST, HEADER + PAIR + FIRST + ">ref2 q1 5000000000 80\n",
            HEADER + ">ref1 q1 100\n" + FIRST, HEADER + ">q1 ref1 80 100\n" + FIRST,
            HEADER + ">ref1 q1 100 81\n" + FIRST, HEADER + ">ref1 q1 99 80\n" + FIRST,
            HEADER + ">ref1 q2 100 80\n" + FIRST, HEADER + ">ref1 q1 9223372036854775808 80\n" + FIRST
    })
    void rejectsMissingOrMismatchedHeaders(String text) {
        assertThrows(IOException.class, () -> read(text));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "1 20 80 61 0 0 0\n", "1 20 80 61 0 0 0\n0", FIRST + "0\n", FIRST + "junk\n",
            "0 10 1 11 0 0 0\n0\n", "100 101 1 2 0 0 0\n0\n", "10 1 1 10 0 0 0\n0\n",
            "1 10 0 9 0 0 0\n0\n", "1 10 72 81 0 0 0\n0\n", "1 10 81 72 0 0 0\n0\n",
            "1 10 1 10 0 0 0 0\n0\n", "1 10 1 10 0 0\n0\n", "1 10 1 10 0 0 1\n0\n",
            "1 10 1 10 -1 0 0\n0\n", "1 10 1 10 11 0 0\n0\n", "1 10 1 10 0 11 0\n0\n",
            "1 10 1 9 1 1 0\n-5\n0\n", "1 10 1 9 1 1 0\n0\n", "1 10 1 9 0 1 0\n1\n0\n",
            "1 9 1 10 1 0 0\n-1\n0\n", "1 10 1 9 1 1 0\n5\n", "1 10 1 9 1 1 0\n11\n0\n",
            "1 10 1 10 2 2 0\n5\n-7\n0\n", "1 10 1 10 2 2 0\n-5\n7\n0\n",
            "1 10 1 10 2 2 0\n-9223372036854775808\n0\n",
            "1 10 1 10 0 0 0\n-0\n", "1 10 1 10 0 0 0\n00\n", "1 10 1 10 0 0 0\n" + PAIR
    })
    void rejectsInvalidAlignmentOrTruncation(String record) {
        assertThrows(IOException.class, () -> read(HEADER + PAIR + record));
    }

    @Test void reportsLineOfFirstImpossibleGap() {
        IOException error = assertThrows(IOException.class, () -> read(HEADER + PAIR + "1 8 2 8 1 1 0\n9\n0\n"));
        assertTrue(error.getMessage().contains("line 5"));
    }
}
