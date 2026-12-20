/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Locale;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class JellyfishDatabaseTest {
    @TempDir Path dir;

    private static final String MATRIX = "{\"alignment\":8,\"format\":\"binary/sorted\",\"key_len\":4,"
            + "\"canonical\":true,\"counter_len\":1,\"val_len\":7,\"size\":4,"
            + "\"matrix1\":{\"r\":2,\"c\":4,\"identity\":false,\"columns\":[2,1,3,1]}}";

    private Path fixture(String json, int... payload) throws IOException {
        var bytes = new ByteArrayOutputStream();
        int header = json.length();
        while ((9 + header) % 8 != 0) header++;
        bytes.writeBytes(String.format(Locale.ROOT, "%09d", header).getBytes(StandardCharsets.US_ASCII));
        bytes.writeBytes(json.getBytes(StandardCharsets.US_ASCII));
        bytes.writeBytes(new byte[header - json.length()]);
        for (int b : payload) bytes.write(b);
        return Files.write(dir.resolve("fixture.jf"), bytes.toByteArray());
    }

    @Test void writerLayoutIsLittleEndianAndByteAligned() throws IOException {
        Path path = dir.resolve("25.jf");
        try (var sink = new JellyfishDatabase.Writer(path, 25)) {
            sink.append(0x01020304050600L, 0xfbadcafeL);
        }
        byte[] bytes = Files.readAllBytes(path);
        int offset = 9 + Integer.parseInt(new String(bytes, 0, 9, StandardCharsets.US_ASCII));
        assertEquals(0, offset % 8);
        String json = new String(bytes, 9, offset - 9, StandardCharsets.US_ASCII);
        assertTrue(json.startsWith("{"));
        assertTrue(json.contains("\"size\":1125899906842624"));
        assertTrue(json.contains("\"key_len\":50"));
        assertTrue(json.contains("\"counter_len\":4"));
        assertTrue(json.contains("\"identity\":true"));
        assertTrue(json.contains("\"canonical\":true"));
        for (int i = json.lastIndexOf('}') + 1; i < json.length(); i++) assertEquals(0, json.charAt(i));
        assertArrayEquals(new byte[]{0,6,5,4,3,2,1,(byte)0xfe,(byte)0xca,(byte)0xad,(byte)0xfb},
                Arrays.copyOfRange(bytes, offset, bytes.length));
        try (var db = JellyfishDatabase.open(path)) {
            assertEquals(25, db.k());
            assertEquals(4, db.counterBytes());
            assertEquals(1L, db.records());
            db.verify();
            assertEquals(0xfbadcafeL, db.count(0x01020304050600L));
        }
    }

    @Test void matrixOrderAndCollisionsAreSearchable() throws IOException {
        // Independent 2-mer fixture. Position groups are 0:(AA,CC), 1:(AC,CA),
        // 2:(AT,CG,GA), 3:(AG,GC,TA). Omit CA and CG to test absent keys.
        Path path = fixture(MATRIX, 0,5, 5,6, 1,7, 3,8, 8,9, 2,10, 9,11, 12,255);
        try (var db = JellyfishDatabase.open(path)) {
            assertEquals(8, db.records());
            db.verify();
            assertEquals(5, db.count(0));
            assertEquals(6, db.count(5));
            assertEquals(7, db.count(1));
            assertEquals(8, db.count(3));
            assertEquals(9, db.count(8));
            assertEquals(10, db.count(2));
            assertEquals(11, db.count(9));
            assertEquals(255, db.count(12));
            assertEquals(0, db.count(4));
            assertEquals(0, db.count(6));
        }
    }

    @Test void rectangularIdentityUsesLowBits() throws IOException {
        String identity = MATRIX.replace("\"identity\":false,\"columns\":[2,1,3,1]", "\"identity\":true");
        try (var db = JellyfishDatabase.open(fixture(identity, 0,3, 4,7, 8,8, 12,1, 1,2, 5,9, 2,5, 3,6))) {
            db.verify();
            assertEquals(1, db.count(12));
            assertEquals(2, db.count(1));
            assertEquals(0, db.count(6));
        }
    }

    @ParameterizedTest @ValueSource(ints={1,2,3,4})
    void countsSaturateWithoutWrapping(int width) throws IOException {
        long limit = (1L << (8 * width)) - 1;
        Path path = dir.resolve("31.jf");
        try (var sink = new JellyfishDatabase.Writer(path, 31, width)) {
            sink.append(0, limit - 1);
            sink.append(4, limit);
            sink.append(8, limit + 1);
            sink.append(1L << 60, Long.MAX_VALUE);
        }
        try (var db = JellyfishDatabase.open(path)) {
            db.verify();
            assertEquals(31, db.k());
            assertEquals(width, db.counterBytes());
            assertEquals(limit - 1, db.count(0));
            assertEquals(limit, db.count(4));
            assertEquals(limit, db.count(8));
            assertEquals(limit, db.count(1L << 60));
            assertEquals(0, db.count(12));
        }
    }

    @Test void emptyDatabaseAndClosedHandle() throws IOException {
        Path path = dir.resolve("empty.jf");
        new JellyfishDatabase.Writer(path, 1).close();
        var db = JellyfishDatabase.open(path);
        try (db) {
            db.verify();
            assertEquals(0L, db.records());
            assertEquals(0L, db.count(0));
            assertEquals(0L, db.count(1));
            assertThrows(IOException.class, () -> db.count(2)); // G is not canonical
            assertThrows(IOException.class, () -> db.count(4));
        }
        assertThrows(IOException.class, () -> db.count(0));
        Files.delete(path);
    }

    @Test void searchSurvivesCacheEvictionAndLastPartialBlock() throws IOException {
        Path path = dir.resolve("many.jf");
        int rows = 230_017; // more than two MiB of records, 11 bytes each
        try (var sink = new JellyfishDatabase.Writer(path, 25)) {
            for (int i = 0; i < rows; i++) sink.append(4L * i, i + 1L);
        }
        try (var db = JellyfishDatabase.open(path)) {
            assertEquals(rows, db.records());
            assertEquals(rows, db.count(4L * (rows - 1)));
            db.verify();
            for (int i = rows - 1; i > 0; i -= 197) {
                assertEquals(i + 1L, db.count(4L * i));
                assertEquals(0, db.count(4L * i + 1));
            }
            assertEquals(1L, db.count(0));
            assertEquals(0L, db.count(4L * rows));
        }
    }

    @Test void writerRejectsInvalidOrUnsortedRecordsAndReuse() throws IOException {
        Path path = dir.resolve("bad.jf");
        assertThrows(IOException.class, () -> new JellyfishDatabase.Writer(path, 0));
        assertThrows(IOException.class, () -> new JellyfishDatabase.Writer(path, 32));
        assertThrows(IOException.class, () -> new JellyfishDatabase.Writer(path, 25, 0));
        assertThrows(IOException.class, () -> new JellyfishDatabase.Writer(path, 25, 5));
        assertFalse(Files.exists(path));
        try (var sink = new JellyfishDatabase.Writer(path, 2)) {
            assertThrows(IOException.class, () -> sink.append(-1, 1));
            assertThrows(IOException.class, () -> sink.append(0, -1));
            assertThrows(IOException.class, () -> sink.append(0, 0));
            sink.append(1, 4);
            assertThrows(IOException.class, () -> sink.append(0, 1));
            assertThrows(IOException.class, () -> sink.append(1, 8));
            assertThrows(IOException.class, () -> sink.append(15, 1)); // TT
            assertThrows(IOException.class, () -> sink.append(16, 1));
        }
        byte[] bytes = Files.readAllBytes(path);
        assertThrows(IOException.class, () -> new JellyfishDatabase.Writer(path, 2));
        assertArrayEquals(bytes, Files.readAllBytes(path));
    }

    @Test void rejectsInvalidLengthPaddingAndTruncation() throws IOException {
        Path p = fixture(MATRIX + " ", 0, 5);
        byte[] valid = Files.readAllBytes(p);
        for (int length : new int[]{0, 8, 9, valid.length-3, valid.length-1}) {
            Files.write(p, Arrays.copyOf(valid, length));
            assertThrows(IOException.class, () -> JellyfishDatabase.open(p));
        }
        for (String prefix : new String[]{"00000A008", "000000000", "999999999"}) {
            Files.writeString(p, prefix + "{}");
            assertThrows(IOException.class, () -> JellyfishDatabase.open(p));
        }
        assertEquals(0, valid[valid.length - 3]);
        valid[valid.length - 3] = 1;
        Files.write(p, valid);
        assertThrows(IOException.class, () -> JellyfishDatabase.open(p));
    }

    @Test void rejectsMalformedOrUnsupportedMetadata() throws IOException {
        for (String json : new String[]{
                MATRIX.replace("binary/sorted", "text/sorted"),
                MATRIX.replace("true", "false"),
                MATRIX.replace("true", "1"),
                MATRIX.replace("true", "true,\"canonical\":true"),
                MATRIX.replace("\"key_len\":4", "\"key_len\":3"),
                MATRIX.replace("\"counter_len\":1", "\"counter_len\":8"),
                MATRIX.replace("\"counter_len\":1", "\"counter_len\":1.5"),
                MATRIX.replace("\"size\":4", "\"size\":3"),
                MATRIX.replace("\"size\":4", "\"size\":8"),
                MATRIX.replace("\"c\":4", "\"c\":5"),
                MATRIX.replace("[2,1,3,1]", "[2,1,3]"),
                MATRIX.replace("[2,1,3,1]", "[2,1,4,1]"),
                MATRIX.replace("[2,1,3,1]", "[2,1,null,1]"),
                MATRIX.replace("false", "\"false\"")}) {
            Path p = fixture(json, 0, 4);
            assertThrows(IOException.class, () -> JellyfishDatabase.open(p), json);
        }
    }

    @Test void verifyFindsUnsortedTiedDuplicatePaddedAndInvalidRecords() throws IOException {
        for (int[] payload : new int[][]{
                {1,3, 5,8}, // decreasing matrix position
                {5,3, 0,2}, // decreasing key within a bucket
                {0,1, 0,3}, // duplicate key
                {16,1},     // high padding bits
                {0,0},      // zero count
                {15,1}}) {  // TT is not canonical
            try (var db = JellyfishDatabase.open(fixture(MATRIX, payload))) {
                assertThrows(IOException.class, db::verify);
            }
        }
    }
}
