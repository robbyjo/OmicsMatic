/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class T1kReadsTest {
    @TempDir Path dir;

    private static String record(String id) {
        return "@" + id + "\nACGTN\n+\n!~+@?\n";
    }

    private long check(String first, String second) throws IOException {
        return T1kReads.check(Files.writeString(dir.resolve("one.fq"), first),
                Files.writeString(dir.resolve("two.fq"), second));
    }

    private static byte[] gzip(String text) throws IOException {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new GZIPOutputStream(bytes)) {
            stream.write(text.getBytes(StandardCharsets.US_ASCII));
        }
        return bytes.toByteArray();
    }

    private static byte[] join(byte[] first, byte[] second) {
        byte[] all = Arrays.copyOf(first, first.length + second.length);
        System.arraycopy(second, 0, all, first.length, second.length);
        return all;
    }

    @Test void acceptsCommonHeaderStylesAndBothKindsOfRepeatedIdentifier() throws IOException {
        String left = record("bare") + record("suffix/1") + record("read\t1:N:0:ATGC")
                + "@pair/1 1:Y:0:NN\nG\n+pair/1\n!\n";
        String right = record("bare") + record("suffix/2") + record("read 2:N:0:ATGC")
                + "@pair/2 2:Y:0:NN\nCT\n+pair/2 2:Y:0:NN\n~~";
        assertEquals(4, check(left.replace("\n", "\r\n"), right));
    }

    @Test void supportsBothEmptyInputsAndRequiresSeparateFiles() throws IOException {
        assertEquals(0, check("", ""));
        Path first = Files.write(dir.resolve("one"), gzip(""));
        Path second = Files.write(dir.resolve("two"), gzip(""));
        assertEquals(0, T1kReads.check(first, second));
        assertThrows(IOException.class, () -> T1kReads.check(first, dir.resolve("./one")));
    }

    @Test void detectsCompressionByContentAndReadsThroughAllMemberBoundaries() throws IOException {
        String text = record("paired/1").repeat(5_000);
        Path left = Files.write(dir.resolve("plain.fq"),
                join(gzip(text.substring(0, 8)), join(gzip(""), gzip(text.substring(8)))));
        Path right = Files.writeString(dir.resolve("reads.gz"), record("paired/2").repeat(5_000));
        assertEquals(5_000, T1kReads.check(left, right));
    }

    @Test void checksEveryGzipTrailerAndRequiresPhysicalEof() throws IOException {
        byte[] first = gzip(record("a"));
        byte[] second = gzip(record("b"));
        Path right = Files.writeString(dir.resolve("reads.fq"), record("a") + record("b"));
        byte[] crc = second.clone();
        crc[crc.length - 8] ^= 1;
        byte[] size = second.clone();
        size[size.length - 4] ^= 1;
        for (byte[] damaged : new byte[][] {crc, size, Arrays.copyOf(second, second.length - 1),
                join(second, new byte[]{31, (byte)139}), join(second, new byte[]{0})}) {
            Path left = Files.write(dir.resolve("private.dat"), join(first, damaged));
            IOException error = assertThrows(IOException.class, () -> T1kReads.check(left, right));
            assertTrue(error.getMessage().contains("record"));
            assertTrue(error.getMessage().contains("gzip"));
            assertFalse(error.getMessage().contains("private"));
        }
    }

    @Test void rejectsIncompleteGzipEvenWhenNoReadWasExpected() throws IOException {
        Path left = Files.write(dir.resolve("empty"), gzip(""));
        for (int length : new int[]{2, 9, 11, 16}) {
            Path right = Files.write(dir.resolve("short"), Arrays.copyOf(gzip(""), length));
            assertThrows(IOException.class, () -> T1kReads.check(left, right));
        }
    }

    @Test void enforcesShortReadAndLineLimitsBeforeRetainingLongLines() throws IOException {
        String header = "id " + "x".repeat(16_384 - 4);
        String atLimit = "@" + header + "\n" + "A".repeat(1_024) + "\n+" + header
                + "\n" + "!".repeat(1_024) + "\n";
        assertEquals(1, check(atLimit, atLimit.replace("\n", "\r\n")));
        String tooLong = "@id\n" + "A".repeat(1_025) + "\n+\n" + "!".repeat(1_025) + "\n";
        assertThrows(IOException.class, () -> check(tooLong, tooLong));
        assertThrows(IOException.class, () -> check(record(header + "x"), record("id")));
        assertThrows(IOException.class, () -> check("@id\nA\n+" + header + "x\n!\n", record("id")));
        assertThrows(IOException.class, () -> check(record("id"), "@id\nA\n+\n" + "!".repeat(1_025)));
    }

    @Test void rejectsOutOfOrderAndUnequalPopulationsWithoutEchoingReadNames() {
        String a = record("first");
        String b = record("private-id");
        String c = record("other-id");
        IOException error = assertThrows(IOException.class, () -> check(a + b + c, a + c + b));
        assertTrue(error.getMessage().contains("record 2"));
        assertFalse(error.getMessage().contains("private-id"));
        assertFalse(error.getMessage().contains("other-id"));
        assertThrows(IOException.class, () -> check(a, a + b));
        assertThrows(IOException.class, () -> check(a + b, a));
        assertThrows(IOException.class, () -> check("", a));
    }

    @ParameterizedTest
    @ValueSource(strings={"id/2|id/1", "id/1|id/1", "id/1|id", "id|id/2", "/1|/2", "id/3|id/3",
            "id 2:N:0:A|id 1:N:0:A", "id 1:N:0:A|id", "id|id 2:N:0:A", "id/1 2:N:0:A|id/2 2:N:0:A",
            "id 1:N:0:A|id 1:N:0:A", "id/1|id 2:N:0:A", "id 1:N:0:A|id 3:N:0:A"})
    void rejectsReversedMissingOrConflictingMateMarkers(String pair) {
        int cut = pair.indexOf('|');
        assertThrows(IOException.class, () -> check(record(pair.substring(0, cut)), record(pair.substring(cut + 1))));
    }

    @ParameterizedTest
    @ValueSource(strings={"\n", "@id", "@id\nAC\n", "@id\nAC\n+\n", "@id\nAC\n+\n!", "@id\nAC\n+\n!!!\n",
            "id\nA\n+\n!\n", "@\nA\n+\n!\n", "@ id\nA\n+\n!\n", "@id \u00e9\nA\n+\n!\n",
            "@id\n\n+\n\n", "@id\nA\nC\n+\n!!\n", "@id\nAC\n+\n!\n!\n", "@id\nA\n-\n!\n",
            "@id\nA\n+other\n!\n", "@id\nA\n+id/2\n!\n", "@id\nA\n+ \n!\n",
            "@id\nR\n+\n!\n", "@id\na\n+\n!\n", "@id\nA\n+\n \n", "@id\nA\n+\n\u007f\n",
            "@id\nA\n+\n\t\n", "@id\rA\n+\n!\n", "@id\nA\n+\n!\r"})
    void rejectsMalformedUnwrappedRecords(String bad) {
        String first = record("ok");
        IOException error = assertThrows(IOException.class, () -> check(first + bad, first + record("id")));
        assertTrue(error.getMessage().contains("record 2"));
    }

    @Test void checksMateMarkersOnRepeatedPlusHeaders() {
        String right = "@id 2:N:0:A\nN\n+id 1:N:0:A\n!\n";
        assertThrows(IOException.class, () -> check(record("id 1:N:0:A"), right));
    }
}
