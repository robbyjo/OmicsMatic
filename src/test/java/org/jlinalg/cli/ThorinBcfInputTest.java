/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Stream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;
import org.junit.jupiter.params.provider.ValueSource;

class ThorinBcfInputTest {
    @TempDir Path dir;

    // Independent two-sample BCF 2.2 records with GT:DP, or just DP when GT is absent.
    private static byte[] wire(int rid, int bp, String id, int alleles, int... gt) {
        return wire(rid, bp, id, Arrays.copyOf(new String[] {"A", "G", "T"}, alleles), 1, new int[0], gt);
    }

    private static byte[] span(String ref, String alt, int length, int... end) {
        return wire(0, 10, "", new String[] {ref, alt}, length, end, 2, 5, 4, 4);
    }

    private static byte[] wire(int rid, int bp, String id, String[] alleles, int length, int[] end, int... gt) {
        var b = ByteBuffer.allocate(128).order(ByteOrder.LITTLE_ENDIAN);
        b.position(8);
        b.putInt(rid).putInt(bp - 1).putInt(length).putInt(0x7f800001)
                .putInt(alleles.length << 16 | (end.length == 0 ? 0 : 1))
                .putInt((gt.length == 0 ? 1 : 2) << 24 | 2);
        b.put((byte) (id.length() << 4 | 7)).put(id.getBytes(StandardCharsets.US_ASCII));
        for (String allele : alleles)
            b.put((byte) (allele.length() << 4 | 7)).put(allele.getBytes(StandardCharsets.US_ASCII));
        b.put((byte) 0x11).put((byte) 0); // PASS
        if (end.length != 0) {
            b.put((byte) 0x11).put((byte) 3).put((byte) (end.length << 4 | 1));
            for (int value : end) b.put((byte) value);
        }
        int sharedEnd = b.position();
        if (gt.length != 0) {
            b.put((byte) 0x11).put((byte) 1).put((byte) ((gt.length / 2) << 4 | 1));
            for (int value : gt) b.put((byte) value);
        }
        b.put(new byte[] {0x11, 2, 0x11, 14, 32});
        b.putInt(0, sharedEnd - 8).putInt(4, b.position() - sharedEnd);
        return Arrays.copyOf(b.array(), b.position());
    }

    private Path source(boolean compressed, byte[]... records) throws IOException {
        byte[] header = ("""
                ##fileformat=VCFv4.2
                ##FILTER=<ID=PASS,Description="All filters passed",IDX=0>
                ##contig=<ID=20,IDX=0>
                ##contig=<ID=21,IDX=1>
                ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype",IDX=1>
                ##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth",IDX=2>
                ##INFO=<ID=END,Number=1,Type=Integer,Description="End",IDX=3>
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZ\tA
                """ + '\0').getBytes(StandardCharsets.UTF_8);
        Path input = dir.resolve("panel.bcf");
        try (var out = compressed ? new BlockCompressedOutputStream(input.toFile()) : Files.newOutputStream(input)) {
            out.write(new byte[] {'B', 'C', 'F', 2, 2});
            out.write(ByteBuffer.allocate(4).order(ByteOrder.LITTLE_ENDIAN).putInt(header.length).array());
            out.write(header);
            for (byte[] record : records) out.write(record);
        }
        return input;
    }

    @Test void projectsBgzfGtDpWithoutChangingSampleOrderOrPhase() throws IOException {
        Path input = source(true, wire(0, 7, "rs7", 2, 2, 5, 4, 4), wire(0, 82, "", 2, 4, 3, 2, 2),
                wire(1, 1, "other", 3, 0, 0, 2, 4));
        Path output = dir.resolve("selected.vcf");
        ThorinBcfInput.convert(input, output, "20");
        assertEquals(List.of("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZ\tA",
                "20\t7\trs7\tA\tG\t.\t.\t.\tGT\t0|1\t1/1",
                "20\t82\t.\tA\tG\t.\t.\t.\tGT\t1|0\t0/0"),
                Files.readAllLines(output).stream().filter(s -> !s.startsWith("##")).toList());
        try (var panel = new ThorinCli.Panel(output, "20")) {
            assertArrayEquals(new int[] {1, 2, 3}, panel.next().alleles().stream().toArray());
            assertArrayEquals(new int[] {0}, panel.next().alleles().stream().toArray());
            assertNull(panel.next());
        }
    }

    static Stream<Arguments> invalidRows() {
        return Stream.of(
                Arguments.of("Expected GT", wire(0, 10, "", 2)),
                Arguments.of("complete diploid", wire(0, 10, "", 2, 0, 5, 4, 4)),
                Arguments.of("complete diploid", wire(0, 10, "", 2, 2, 1, 4, 4)),
                Arguments.of("complete diploid", wire(0, 10, "", 2, 2, 5, -128, 4)),
                Arguments.of("complete diploid", wire(0, 10, "", 2, 2, 5, 4, -127)),
                Arguments.of("diploid", wire(0, 10, "", 2, 2, 4)),
                Arguments.of("diploid", wire(0, 10, "", 2, 2, 5, 5, 4, 5, 5)),
                Arguments.of("Phase every", wire(0, 10, "", 2, 3, 4, 2, 3)),
                Arguments.of("biallelic", wire(0, 10, "", 3, 2, 5, 2, 7)),
                Arguments.of("biallelic", span("A", "<DEL>", 1)),
                Arguments.of("reference length", span("AT", "A", 1)),
                Arguments.of("INFO/END", span("AT", "A", 2, 10)),
                Arguments.of("INFO/END", span("AT", "A", 2, 11, 11)),
                Arguments.of("INFO/END", span("AT", "A", 2, -128)),
                Arguments.of("Sort BCF", wire(0, 7, "", 2, 2, 5, 4, 4)),
                Arguments.of("Sort BCF", wire(0, 6, "", 2, 2, 5, 4, 4)));
    }

    private ThorinCli.Marker vcfMarker(String alt, String info) throws IOException {
        Path path = Files.writeString(dir.resolve("direct.vcf"),
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tZ\tA\n"
                + "20\t10\t.\tAT\t" + alt + "\t.\t.\t" + info + "\tGT\t0|1\t1/1\n");
        try (var panel = new ThorinCli.Panel(path, "20")) {
            return panel.next();
        }
    }

    @ParameterizedTest @ValueSource(strings = {"<DEL>", "*", "A]21:42]", ".A"})
    void rejectsNonLiteralAlleles(String alt) {
        var failure = assertThrows(IOException.class, () -> vcfMarker(alt, "END=11"));
        assertTrue(failure.getMessage().contains("biallelic"), failure::getMessage);
    }

    @ParameterizedTest @ValueSource(strings = {"END", "END=", "END=.", "END=10", "END=12", "END=11,11",
            "END=11;END=11", "DP=7;END=11.0", "END=2147483648", "END =11", "END:11", "END 11"})
    void rejectsInvalidVcfEnd(String info) {
        var failure = assertThrows(IOException.class, () -> vcfMarker("A", info));
        assertTrue(failure.getMessage().contains("INFO/END"), failure::getMessage);
    }

    @Test void keepsAnExplicitDeletionWithConsistentSpan() throws IOException {
        var direct = vcfMarker("A", "DP=7;END=11;OTHER_END=99;END_POS=999");
        Path output = dir.resolve("projected.vcf");
        ThorinBcfInput.convert(source(true, span("AT", "A", 2, 11)), output, "20");
        try (var panel = new ThorinCli.Panel(output, "20")) {
            assertEquals(direct, panel.next());
        }
    }

    @ParameterizedTest @MethodSource("invalidRows")
    void refusesPartialResults(String reason, byte[] bad) throws IOException {
        Path input = source(false, wire(0, 7, "first", 2, 2, 5, 4, 4), bad);
        Path output = dir.resolve("partial.vcf");
        var failure = assertThrows(IOException.class, () -> ThorinBcfInput.convert(input, output, "20"));
        assertTrue(failure.getMessage().contains(reason), failure::getMessage);
        assertFalse(Files.exists(output));
    }

    @Test void exactContigRequiredAndExistingFilesPreserved() throws IOException {
        Path input = source(false, wire(0, 7, "first", 2, 2, 5, 4, 4));
        Path output = dir.resolve("existing.vcf");
        var failure = assertThrows(IOException.class, () -> ThorinBcfInput.convert(input, output, "chr20"));
        assertTrue(failure.getMessage().contains("No BCF records"), failure::getMessage);
        assertFalse(Files.exists(output));
        Files.writeString(output, "untouched");
        assertThrows(IOException.class, () -> ThorinBcfInput.convert(input, output, "20"));
        assertEquals("untouched", Files.readString(output));
    }
}
