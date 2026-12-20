/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class RtgMergeQcTest {
    private static final String VERSION = "##fileformat=VCFv4.2\n";
    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tperson";
    private static final String ONE = VERSION + HEADER + "\n";
    private static final String PREFIX = "chr2\t100\t.\tA\tC\t.\tPASS\t.\t";
    private static final String ROW = PREFIX + "GT\t1|0\n";

    @TempDir Path dir;

    private RtgMergeQc.Stats read(String vcf) throws IOException {
        return RtgMergeQc.inspect(Files.writeString(dir.resolve("raw.vcf.gz"), vcf));
    }

    @Test void countsCallsWithoutCollapsingOverlapsOrDuplicates() throws IOException {
        String header = VERSION + "##contig=<ID=\"chr1\",length=120,assembly=\"human,primary\">\n"
                + "##contig=<ID=chr2>\n##contig=<length=200,ID=chr3>\n" + HEADER + "\tpair\n";
        String data = PREFIX + "GT:PS\t1|0:90\t.\n"
                + PREFIX + "GT:PS\t1|0:90\t.\n"
                + "chr2\t100\tdup\tAC\tA\t0\t.\t.\tGT\t0/1\t1\n"
                + "chr2\t101\t.\tC\tG,T\t5.8e+2\tPASS\t.\tGT:DP\t2|1\t0/1|2:12\n"
                + "chr1\t1\t.\tG\t.\t.\t.\t.\tGT\t0/0\t0|.\n";
        var stats = read(header + data);
        assertEquals(new RtgMergeQc.Stats(List.of("person", "pair"), 5, 3, 3, 3, 1, 0, 1, 2,
                Map.of("chr1", 120L, "chr3", 200L)), stats);
        assertEquals(List.of("chr1", "chr3"), List.copyOf(stats.contigs().keySet()));
        assertThrows(UnsupportedOperationException.class, () -> stats.samples().clear());
        assertThrows(UnsupportedOperationException.class, () -> stats.contigs().clear());
    }

    @Test void missingValuesAndPartialGenotypesRemainMissing() throws IOException {
        var s = read(ONE + PREFIX + "GT:DP\t./.:10\n" + PREFIX + "GT\t.|1\n"
                + PREFIX + "DP\t19\n" + PREFIX + ".\t.\n" + PREFIX + "GT:DP\t.\n"
                + PREFIX + "GT:DP\t1\n" + PREFIX + "GT\t0|1|0");
        assertEquals(5, s.missing());
        assertEquals(1, s.haploid());
        assertEquals(1, s.phased());
        assertEquals(0, s.unphased());
        assertEquals(7, s.records());
        assertEquals(6, s.repeatedPositions());
        assertTrue(s.contigs().isEmpty());
    }

    @Test void countsSymbolicRecordsAndBreakendsOnceEach() throws IOException {
        StringBuilder rows = new StringBuilder(ONE);
        for (String alt : List.of("<DEL>", "<INS:ME:ALU>", "*", "A,<NON_REF>", "<DUP>,<INV>",
                "G[chr2:200[", "A]chr2:101]", "[chr1:1[G", "]chr1:1]CT", ".A", "T.")) {
            rows.append("chr1\t100\t.\tC\t").append(alt).append("\t42\tPASS\t.\tGT\t0|1\n");
        }
        var s = read(rows.toString());
        assertEquals(11, s.records());
        assertEquals(11, s.symbolic());
        assertEquals(2, s.multiallelic());
        assertEquals(11, s.phased());
    }

    @Test void validHeaderOnlyHasZeroRecords() throws IOException {
        assertEquals(new RtgMergeQc.Stats(List.of("person"), 0, 0, 0, 0, 0, 0, 0, 0, Map.of()), read(ONE));
    }

    private static byte[] gzip(String str) throws IOException {
        var buffer = new ByteArrayOutputStream();
        try (var out = new GZIPOutputStream(buffer)) {
            out.write(str.getBytes(StandardCharsets.UTF_8));
        }
        return buffer.toByteArray();
    }

    // Small BGZF member with the extra BC subfield and the original gzip payload and trailer.
    private static byte[] block(String text) throws IOException {
        byte[] data = gzip(text);
        int size = data.length + 8 - 1;
        data[3] = 4;
        var out = new ByteArrayOutputStream();
        out.write(data, 0, 10);
        out.write(new byte[]{6, 0, 'B', 'C', 2, 0, (byte) size, (byte) (size >>> 8)});
        out.write(data, 10, data.length - 10);
        return out.toByteArray();
    }

    @Test void detectsCompressionByContentAndChecksTrailingMembers() throws IOException {
        String input = (ONE + ROW).replace("\n", "\r\n");
        var expected = read(input);
        Path path = dir.resolve("calls.dat");
        assertEquals(expected, RtgMergeQc.inspect(Files.write(path, gzip(input))));
        var stream = new ByteArrayOutputStream();
        stream.write(block(input.substring(0, 35)));
        stream.write(block(input.substring(35)));
        stream.write(block(""));
        assertEquals(expected, RtgMergeQc.inspect(Files.write(path, stream.toByteArray())));
        byte[] corrupt = stream.toByteArray();
        corrupt[corrupt.length - 8] ^= 1;
        Files.write(path, corrupt);
        assertThrows(IOException.class, () -> RtgMergeQc.inspect(path));
        stream.write(0);
        Files.write(path, stream.toByteArray());
        assertThrows(IOException.class, () -> RtgMergeQc.inspect(path));
    }

    @Test void rejectsReappearingContigsAndRegressions() {
        assertThrows(IOException.class, () -> read(ONE + ROW + ROW.replace("100", "99")));
        assertThrows(IOException.class, () -> read(ONE + ROW + ROW.replace("chr2", "chr3") + ROW));
    }

    @Test void refusesInvalidHeaders() {
        for (String header : List.of("", HEADER, VERSION, ONE + ONE, VERSION + VERSION + HEADER, ONE + "\n",
                VERSION + HEADER + "\tperson\n", VERSION + HEADER + "\tB\tC\n", VERSION + HEADER + "\t\n",
                VERSION + HEADER.replace("FORMAT", "QUAL"), VERSION + HEADER.replace("\tperson", ""),
                VERSION + "##contig=<ID=x>\n##contig=<ID=x,length=3>\n" + HEADER)) {
            assertThrows(IOException.class, () -> read(header), header);
        }
    }

    @ParameterizedTest
    @ValueSource(strings = {"length=20", "ID=", "ID=chr1,length=0", "ID=x,length=-2", "ID=x,length=abc",
            "ID=x,ID=y", "ID=x,length=1,length=1", "ID=x,assembly=\"unclosed", "ID=x,length=9223372036854775808"})
    void rejectsInvalidContigMetadata(String meta) {
        assertThrows(IOException.class, () -> read(VERSION + "##contig=<" + meta + ">\n" + HEADER));
    }

    @ParameterizedTest
    @ValueSource(strings = {"GT\t0/2", "GT\t.|2", "GT\t-1", "GT\t0/", "GT\t|0", "GT\t0//1", "GT\t0|..",
            "GT\t0.|0", "GT\tA", "GT\t9223372036854775809", "GT:GT\t0:1", "GT\t0:1", "GT:DP\t1:",
            "GT\t", "GT", "GT\t1\t2", "GT\t1\u0000", "GT:DP\t0/1::1"})
    void rejectsInvalidFields(String value) {
        assertThrows(IOException.class, () -> read(ONE + PREFIX + value));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", ".", "A,,C", "C,", "?,.", "X", "<DEL", "A[chr1:22]", "A]chr1:33", "A,T,."})
    void rejectsBadOrMissingAltForPositiveGt(String allele) {
        assertThrows(IOException.class, () -> read(ONE + ROW.replace("\tC\t", "\t" + allele + "\t")));
    }

    @Test void rejectsMalformedSiteCoordinatesAndUtf8() throws IOException {
        for (String pos : List.of("0", "-1", "2147483648", "1.0", "+1", "1 2", "1e4"))
            assertThrows(IOException.class, () -> read(ONE + ROW.replace("100", pos)));
        assertThrows(IOException.class, () -> read(ONE + ROW.replace("\tA\t", "\tX\t")));
        assertThrows(IOException.class, () -> read(ONE + ROW.replace("\t.\tPASS", "\tNaN\tPASS")));
        Path encoded = dir.resolve("bad.vcf");
        byte[] b = (ONE + ROW).getBytes(StandardCharsets.UTF_8);
        b[3] = (byte) 0xFF;
        Files.write(encoded, b);
        assertThrows(IOException.class, () -> RtgMergeQc.inspect(encoded));
    }
}
