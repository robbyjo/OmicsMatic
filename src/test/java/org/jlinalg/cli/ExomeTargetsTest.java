/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.Random;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ExomeTargetsTest {
    @TempDir Path dir;

    private ExomeTargets load(String bed) throws IOException {
        return ExomeTargets.read(Files.writeString(dir.resolve("input.bed"), bed));
    }

    private static byte[] gzip(String... members) throws IOException {
        var bytes = new ByteArrayOutputStream();
        for (String text : members) {
            try (var gz = new GZIPOutputStream(bytes)) {
                gz.write(text.getBytes(StandardCharsets.UTF_8));
            }
        }
        return bytes.toByteArray();
    }

    @Test void includesExactlyOneBasedAnchorsWithinHalfOpenIntervals() throws IOException {
        var t = load("# comment\r\n\r\nchr1\t3\t6\tfeature\t2\r\nchr1\t8\t9");
        assertEquals(4, t.bases());
        for (long p = -1; p <= 10; p++)
            assertEquals(p == 4 || p == 5 || p == 6 || p == 9, t.contains("chr1", p));
        assertFalse(t.contains("1", 4));
        assertFalse(t.contains("CHR1", 4));
    }

    @Test void unsortedBridgeJoinsMultipleIntervalsAndCountsDuplicatesOnce() throws IOException {
        var t = load("1\t8\t13\nchr1\t0\t2\n1\t2\t4\n1\t6\t7\n1\t4\t8\n1\t3\t5\n1\t2\t13\n");
        assertEquals(13, t.bases());
        assertTrue(t.contains("chr1", 1));
        assertFalse(t.contains("1", 1));
        for (long p = 3; p <= 13; p++) assertTrue(t.contains("1", p));
    }

    @Test void matchesIndependentBaseMask() throws IOException {
        var random = new Random(7246);
        var text = new StringBuilder();
        var mask = new boolean[4][1024];
        for (int i = 0; i < 300; i++) {
            int c = random.nextInt(mask.length), start = random.nextInt(1000);
            int end = start + random.nextInt(24) + 1;
            Arrays.fill(mask[c], start, end, true);
            text.append(c).append('\t').append(start).append('\t').append(end).append('\n');
        }
        var t = load(text.toString());
        long count = 0;
        for (int c = 0; c < mask.length; c++) {
            for (int i = 0; i < mask[c].length; i++) {
                assertEquals(mask[c][i], t.contains(Integer.toString(c), i + 1));
                if (mask[c][i]) count++;
            }
        }
        assertEquals(count, t.bases());
    }

    @Test void checksEmptyCoverageAndInvalidIntervals() {
        for (String bed : List.of("", "#no data\n \n", "chr1 1 2", "\t0\t2", "chr 1\t0\t1",
                "chr\u00a01\t0\t1", "chr1\t5", "chr1\t\t1", "chr1\t0\t", "chr1\t-1\t3",
                "chr1\t0\t-1", "chr1\t1\t1", "chr1\t2\t1", "chr1\t0\t2.5", "chr1\t0\t2 ",
                "chr1\t+1\t2", "chr1\t0\t9223372036854775808"))
            assertThrows(IOException.class, () -> load(bed));
    }

    @Test void distinguishesMaximumCoordinateFromOverflowAcrossContigs() throws IOException {
        String bed = "x\t0\t" + Long.MAX_VALUE + "\nx\t4\t12\n";
        var t = load(bed);
        assertEquals(Long.MAX_VALUE, t.bases());
        assertTrue(t.contains("x", Long.MAX_VALUE));
        assertFalse(t.contains("x", Long.MIN_VALUE));
        assertThrows(IOException.class, () -> load(bed + "y\t0\t1\n"));
    }

    @Test void invalidCoordinateDoesNotLeakIdentifiersOrValues() {
        var ex = assertThrows(IOException.class, () -> load("x\t1\t5\nprivate-id\tprivate-value\t42"));
        assertTrue(ex.getMessage().contains("line 2"));
        assertFalse(ex.getMessage().contains("private"));
        assertNull(ex.getCause());
    }

    @Test void detectsCompressionFromBytesAndReadsEveryMember() throws IOException {
        var plain = Files.writeString(dir.resolve("plain.bed.gz"), "x\t0\t1\n");
        assertEquals(1, ExomeTargets.read(plain).bases());
        var compressed = Files.write(dir.resolve("data"), gzip("x\t0\t2\n", "x\t1\t3\ny\t5\t6\n"));
        var t = ExomeTargets.read(compressed);
        assertEquals(4, t.bases());
        assertTrue(t.contains("y", 6));
    }

    @Test void rejectsIncompleteOrCorruptGzip() throws IOException {
        byte[] bytes = gzip("x\t1\t5\n");
        Path path = dir.resolve("input");
        for (int n : new int[]{2, bytes.length / 2, bytes.length - 1}) {
            Files.write(path, Arrays.copyOf(bytes, n));
            assertThrows(IOException.class, () -> ExomeTargets.read(path));
        }
        bytes[bytes.length - 8] ^= 1;
        Files.write(path, bytes);
        assertThrows(IOException.class, () -> ExomeTargets.read(path));
    }

    @Test void rejectsMalformedUtf8EvenInIgnoredColumns() throws IOException {
        byte[] bytes = "x\t0\t3\tx".getBytes(StandardCharsets.UTF_8);
        bytes[bytes.length - 1] = (byte) 0xff;
        Path path = Files.write(dir.resolve("invalid.bed"), bytes);
        assertThrows(IOException.class, () -> ExomeTargets.read(path));
    }
}
