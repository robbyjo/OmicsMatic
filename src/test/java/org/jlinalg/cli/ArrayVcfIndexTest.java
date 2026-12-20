/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.tribble.index.tabix.TabixIndex;
import htsjdk.tribble.readers.TabixReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static htsjdk.samtools.util.BlockCompressedInputStream.FileTermination.HAS_TERMINATOR_BLOCK;
import static org.junit.jupiter.api.Assertions.*;

class ArrayVcfIndexTest {
    private static final String HEADER = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    private static final String FIRST = "2\t16384\trs1\tACT\tA\t.\tPASS\t.";
    private static final String TIE = "2\t16384\trs2\tA\tC,G\t.\tPASS\t.";
    private static final String SECOND = "1\t1\trs3\tG\tT\t.\tPASS\t.";
    @TempDir Path dir;
    private Path input, data, index;

    @BeforeEach void files() {
        input = dir.resolve("array.vcf");
        data = dir.resolve("array.vcf.gz");
        index = dir.resolve("custom.tbi");
    }

    private void build(String text, long records, int contigs) throws IOException {
        Files.writeString(input, text);
        var stats = ArrayVcfIndex.build(input, data, index);
        assertEquals(records, stats.records());
        assertEquals(contigs, stats.contigs());
        for (Path file : List.of(data, index))
            assertEquals(HAS_TERMINATOR_BLOCK, BlockCompressedInputStream.checkTermination(file));
        try (var in = new BlockCompressedInputStream(data)) {
            assertArrayEquals(text.getBytes(java.nio.charset.StandardCharsets.UTF_8), in.readAllBytes());
        }
    }

    @Test void tiesAndRefSpanAcrossA16KBinBoundary() throws IOException {
        build(HEADER + FIRST + "\n" + TIE + "\n" + SECOND + "\n", 3, 2);
        assertEquals(List.of("2", "1"), new TabixIndex(index).getSequenceNames());
        try (var reader = new TabixReader(data.toString(), index.toString())) {
            // TabixReader takes zero-based, half-open ranges.
            var ties = reader.query("2", 16383, 16384);
            assertEquals(FIRST, ties.next());
            assertEquals(TIE, ties.next());
            assertNull(ties.next());
            var lastBase = reader.query("2", 16385, 16386);
            assertEquals(FIRST, lastBase.next());
            assertNull(lastBase.next());
            assertNull(reader.query("2", 16386, 16387).next());
            assertEquals(SECOND, reader.query("1", 0, 1).next());
        }
    }

    @ParameterizedTest @ValueSource(strings = {"\n", "\r\n", ""})
    void sampleColumnsAndExactFinalNewline(String ending) throws IOException {
        String header = HEADER.replace("#CHROM", "##source=étude\n#CHROM").stripTrailing()
                + "\tFORMAT\tS1\n";
        build(header.replace("\n", ending.isEmpty() ? "\n" : ending) + SECOND + "\tGT\t0|1" + ending, 1, 1);
    }

    @Test void handlesARecordSpanningMultipleBgzfBlocks() throws IOException {
        String row = FIRST.replace("rs1", "x".repeat(140_000));
        build(HEADER + row + "\n" + SECOND + "\n", 2, 2);
        try (var reader = new TabixReader(data.toString(), index.toString())) {
            assertEquals(SECOND, reader.query("1", 0, 1).next());
        }
    }

    @Test void explicitEndAndLargestTabixCoordinateAreIndexed() throws IOException {
        build(HEADER + "1\t1\t.\tA\tG\t.\tPASS\tEND=50000\n"
                + "2\t536870912\t.\tA\tT\t.\tPASS\t.\n", 2, 2);
        var tbi = new TabixIndex(index);
        assertFalse(tbi.getBlocks("1", 50000, 50000).isEmpty());
        assertFalse(tbi.getBlocks("2", 536870912, 536870912).isEmpty());
    }

    @Test void headerOnly() throws IOException {
        build(HEADER, 0, 0);
        assertTrue(new TabixIndex(index).getSequenceNames().isEmpty());
    }

    @ParameterizedTest @ValueSource(strings = {
            FIRST + "\n2\t9\t.\tA\tC\t.\tPASS\t.", FIRST + "\n" + SECOND + "\n" + TIE,
            "1\t0\t.\tA\tT\t.\tPASS\t.", "1\t-1\t.\tA\tT\t.\tPASS\t.",
            "1\t1.5\t.\tA\tT\t.\tPASS\t.", "1\t536870913\t.\tA\tT\t.\tPASS\t.",
            "1\t536870912\t.\tAT\tA\t.\tPASS\t.", "1\t1\t.\tA\tT\t.\tPASS\tEND=536870913",
            "1\t8\t.\tAC\tA\t.\tPASS\tEND=8", "1\t9\t.\tA\t<DEL>\t.\tPASS\tEND=10",
            "1\t9\t.\tA\tA]2:55]\t.\tPASS\t.", "1\t9\t.\tA\t*\t.\tPASS\t.",
            "1\t9\t.\tA\tG", SECOND + "\tGT\t0/1"})
    void rejectsInvalidRecords(String rows) throws IOException {
        Files.writeString(input, HEADER + rows + "\n");
        assertThrows(IOException.class, () -> ArrayVcfIndex.build(input, data, index));
    }

    @Test void malformedUtf8InMetadataFails() throws IOException {
        byte[] bytes = HEADER.replace("#CHROM", "##source=xx\n#CHROM").getBytes(java.nio.charset.StandardCharsets.UTF_8);
        bytes[HEADER.indexOf("#CHROM") + "##source=".length()] = (byte) 0xc3;
        Files.write(input, bytes);
        assertThrows(IOException.class, () -> ArrayVcfIndex.build(input, data, index));
    }

    @ParameterizedTest @ValueSource(booleans = {true, false})
    void refusesToOverwriteEitherOutput(boolean existingIndex) throws IOException {
        Files.writeString(input, HEADER + SECOND + "\n");
        Path existing = Files.writeString(existingIndex ? index : data, "keep");
        assertThrows(IOException.class, () -> ArrayVcfIndex.build(input, data, index));
        assertEquals("keep", Files.readString(existing));
    }
}
