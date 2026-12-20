/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class ArtIlluminaReadsTest {
    @TempDir Path dir;
    private static final String BASES = "ACGTN".repeat(30);
    private static final String QUALITY = "?".repeat(150);

    private static String record(String name) {
        return "@" + name + "\n" + BASES + "\n+\n" + QUALITY + "\n";
    }

    private ArtIlluminaReads.Stats check(String left, String right) throws IOException {
        return ArtIlluminaReads.check(Files.writeString(dir.resolve("r1.fq"), left),
                Files.writeString(dir.resolve("r2.fq"), right));
    }

    @Test void countsBothMatesAndIncludesTheQ30Boundary() throws IOException {
        String first = record("chr6#1-29/1").replace(BASES, "A".repeat(148) + "NN")
                .replace(QUALITY, "!>?~@".repeat(30));
        assertEquals(new ArtIlluminaReads.Stats(1, 300, 240, 32),
                check(first.replace("\n", "\r\n"), record("chr6#1-29/2")));
    }

    @Test void keepsRepeatedIdentifiersAndReadsEveryBuffer() throws IOException {
        int count = 2000;
        assertEquals(new ArtIlluminaReads.Stats(count, 300L * count, 300L * count, 60L * count),
                check(record("x/1").repeat(count), record("x/2").repeat(count)));
    }

    @Test void handlesCrLfAcrossBufferBoundary() throws IOException {
        String id = "x".repeat(65_532);
        assertEquals(1, check(record(id + "/1").replace("\n", "\r\n"), record(id + "/2")).pairs());
        assertThrows(IOException.class, () -> check(record(id + "abc/1"), record(id + "abc/2")));
    }

    @Test void emptyPairIsDistinctFromAnAbsentMateOrSharedFile() throws IOException {
        assertEquals(new ArtIlluminaReads.Stats(0, 0, 0, 0), check("", ""));
        Path left = dir.resolve("r1.fq");
        assertThrows(IOException.class, () -> ArtIlluminaReads.check(left, left));
        assertThrows(IOException.class, () -> ArtIlluminaReads.check(left, dir.resolve("missing")));
        assertThrows(IOException.class, () -> check("", record("x/2")));
        assertThrows(IOException.class, () -> check(record("x/1"), ""));
        assertThrows(IOException.class, () -> check(record("x/1"), record("x/2") + record("y/2")));
    }

    @Test void mismatchedNamesFailWithoutRevealingIdentifiers() {
        IOException error = assertThrows(IOException.class, () ->
                check(record("first/1") + record("private/1"), record("first/2") + record("other/2")));
        assertTrue(error.getMessage().contains("record 2"));
        assertFalse(error.getMessage().contains("private"));
        assertFalse(error.getMessage().contains("other"));
    }

    @ParameterizedTest
    @ValueSource(strings={"a/1|a/1", "a/2|a/1", "a/2|a/2", "a|a", "a/1|a", "/1|/2", "A/1|a/2",
            "ab/1|a/2", "a/1|ab/2", "a 1/1|a 1/2", "a\t/1|a\t/2", "xé/1|xé/2", "a/1|a/3"})
    void checksMateMarkersAndCompleteIdentifier(String pair) {
        int cut = pair.indexOf('|');
        assertThrows(IOException.class, () -> check(record(pair.substring(0, cut)), record(pair.substring(cut + 1))));
    }

    @ParameterizedTest
    @ValueSource(strings={"a", "n", "R", "-", " ", "\t", "\r", "\n", "é", "\u0000"})
    void rejectsInvalidBase(String bad) {
        assertThrows(IOException.class, () ->
                check(record("x/1"), record("x/2").replace(BASES, BASES.substring(1) + bad)));
    }

    @ParameterizedTest
    @ValueSource(strings={" ", "\t", "\n", "\r", "\u007f", "é", "\u0000"})
    void rejectsInvalidQuality(String bad) {
        assertThrows(IOException.class, () ->
                check(record("x/1").replace(QUALITY, bad + QUALITY.substring(1)), record("x/2")));
    }

    @ParameterizedTest
    @ValueSource(strings={"", "-", "+ ", "+x/2", "++"})
    void requiresBarePlus(String separator) {
        assertThrows(IOException.class, () -> check(record("x/1"), record("x/2").replace("+", separator)));
    }

    @Test void rejectsShortLongWrappedOrTruncatedRecords() {
        String a = record("x/1");
        String b = record("x/2");
        for (int n : new int[]{0, 149, 151}) {
            String bases = a.replace(BASES, "G".repeat(n));
            assertThrows(IOException.class, () -> check(bases, b));
            assertThrows(IOException.class, () -> check(bases.replace(QUALITY, "!".repeat(n)), b));
            assertThrows(IOException.class, () -> check(a, b.replace(QUALITY, "!".repeat(n))));
        }
        for (String bad : new String[]{b.substring(1), b.replace("\n", "\r"), b.replace("\n+", "\r+"),
                b.substring(0, b.length() - 2), b.stripTrailing() + "\r", b + "\n", b + "@", b + "garbage",
                b.replace(BASES, BASES.substring(0, 75) + "\n" + BASES.substring(75))}) {
            assertThrows(IOException.class, () -> check(a, bad));
        }
    }
}
