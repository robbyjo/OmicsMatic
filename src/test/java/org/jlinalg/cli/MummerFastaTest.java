/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class MummerFastaTest {
    @TempDir Path dir;

    private static byte[] gzip(String text) throws IOException {
        var bytes = new ByteArrayOutputStream();
        try (var out = new GZIPOutputStream(bytes)) {
            out.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return bytes.toByteArray();
    }

    @Test void preservesIdentifierOrderDescriptionsWrappedLinesAndCase() throws IOException {
        String text = ">Z:2|a.1\tassembly β\r\nACGTRYSWKMBDHVN\r\nacgtryswkmbdhvn\n>A-1 short record\r\nn";
        Path src = Files.writeString(dir.resolve("plain.gz"), text);
        Path dest = dir.resolve("ref.fa");
        Map<String, Long> lengths = MummerFasta.stage(src, dest);
        assertEquals(List.of("Z:2|a.1", "A-1"), List.copyOf(lengths.keySet()));
        assertEquals(Map.of("Z:2|a.1", 30L, "A-1", 1L), lengths);
        assertThrows(UnsupportedOperationException.class, () -> lengths.put("extra", 1L));
        assertEquals(text.replace("\r\n", "\n") + "\n", Files.readString(dest));
        assertEquals(text, Files.readString(src));
    }

    @Test void gzipMagicAndExistingFinalLf() throws IOException {
        String text = ">a\nac\n>A\nGnT\n";
        byte[] input = gzip(text);
        Path src = Files.write(dir.resolve("compressed"), input);
        Path dest = dir.resolve("qry.fa");
        assertEquals(Map.of("a", 2L, "A", 3L), MummerFasta.stage(src, dest));
        assertEquals(text, Files.readString(dest));
        assertArrayEquals(input, Files.readAllBytes(src));
    }

    @ParameterizedTest
    @ValueSource(strings = {
            "", "\n", "NN\n", " >a\nA", ">\nA", "> leading\nA", ">\tleading\nA",
            ">>a\nA", ">a\0x\nA", ">a desc\1\nA", ">a", ">a\n", ">a\n>b\nA",
            ">a\nA\n>b\n", ">a\nA\n>a\nG", ">a first\nA\n>a\tother\nG",
            ">a\nAC-G", ">a\nAC.G", ">a\nAC G", ">a\nN\tG", ">a\nAU", ">a\nX",
            ">a\nN2", ">a\nN>b", ">a\nA\n\n", ">a\rT", ">a\nT\r", ">a\nA\r\r\n"
    })
    void malformedInputLeavesNoStagedCopy(String text) throws IOException {
        Path src = Files.writeString(dir.resolve("source"), text);
        Path dest = dir.resolve("ref.fa");
        IOException error = assertThrows(IOException.class, () -> MummerFasta.stage(src, dest));
        assertTrue(error.getMessage().contains("FASTA line"));
        assertFalse(Files.exists(dest));
        assertEquals(text, Files.readString(src));
    }

    @Test void rejectsCorruptCompressionAndInvalidEncoding() throws IOException {
        byte[] compressed = gzip(">a\nAT\n");
        for (byte[] bad : List.of(Arrays.copyOf(compressed, compressed.length - 1),
                new byte[]{'>', 'a', ' ', (byte) 0xff, '\n', 'A', '\n'})) {
            Path src = Files.write(dir.resolve("data"), bad);
            Path dest = dir.resolve("ref.fa");
            assertThrows(IOException.class, () -> MummerFasta.stage(src, dest));
            assertFalse(Files.exists(dest));
            assertArrayEquals(bad, Files.readAllBytes(src));
        }
    }

    @Test void preservesExistingDestinationsIncludingTheSource() throws IOException {
        Path src = Files.writeString(dir.resolve("data"), ">a\nn\n");
        Path dest = Files.writeString(dir.resolve("ref.fa"), "keep");
        assertThrows(FileAlreadyExistsException.class, () -> MummerFasta.stage(src, dest));
        assertThrows(FileAlreadyExistsException.class, () -> MummerFasta.stage(src, src));
        assertEquals("keep", Files.readString(dest));
        assertEquals(">a\nn\n", Files.readString(src));
    }
}
