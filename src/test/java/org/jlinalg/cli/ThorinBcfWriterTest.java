/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ThorinBcfWriterTest {
    @TempDir Path dir;

    private static final String HEADER = "##fileformat=VCFv4.2\n##contig=<ID=chr20>\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tz\tb\ta\td\n";
    private static final String FIRST = "chr20\t1\t.\tAC\tA\t.\t.\t.\tGT\t1|0\t0/0\t1/1\t0|1\n";
    private static final String SECOND = "chr20\t90\trs8;rs9\tT\tTG\t.\t.\t.\tGT\t1/0\t0|0\t1|1\t0/1\n";

    private Path encode(String text) throws IOException {
        Path input = Files.writeString(dir.resolve("scaffold.vcf"), text);
        Path result = dir.resolve("scaffold.bcf");
        ThorinBcfWriter.write(input, result);
        return result;
    }

    @Test void roundTripsAllEightDiploidGenotypesAndExactSampleOrder() throws IOException {
        Path result = encode(HEADER + FIRST + SECOND);
        try (var stream = new BlockCompressedInputStream(result.toFile())) {
            assertArrayEquals(new byte[]{'B', 'C', 'F', 2, 2}, stream.readNBytes(5));
        }
        var rows = new ArrayList<ShapeitBcf.Row>();
        var report = ShapeitBcf.read(result, ShapeitBcf.Limits.defaults(), new ShapeitBcf.Visitor() {
            @Override public void header(ShapeitBcf.HeaderView view) {
                assertEquals(List.of("z", "b", "a", "d"), view.samples());
                assertEquals(Map.of(0, "chr20"), view.contigs());
            }
            @Override public void row(ShapeitBcf.Row row) { rows.add(row); }
        }, () -> { });
        assertTrue(report.complete());
        assertTrue(report.bgzf());
        assertEquals(2, report.records());
        assertEquals(0, report.firstAllelePhaseBits());
        assertEquals(8, report.genotypeCells());
        for (var row : rows) {
            assertEquals("chr20", row.contig());
            assertEquals(0x7f800001, row.qualityBits());
            assertTrue(row.filters().isEmpty());
            assertTrue(row.info().isEmpty());
            assertEquals(1, row.formats().size());
            assertEquals(2, row.format("GT").width());
        }
        var first = rows.get(0);
        assertEquals(1, first.position());
        assertEquals(".", first.id());
        assertEquals("AC", first.reference());
        assertEquals(2, first.referenceLength());
        assertEquals(List.of("A"), first.alternates());
        assertArrayEquals(new int[]{4, 3, 2, 2, 4, 4, 2, 5}, first.format("GT").integers());
        var second = rows.get(1);
        assertEquals(90, second.position());
        assertEquals("rs8;rs9", second.id());
        assertEquals("T", second.reference());
        assertEquals(List.of("TG"), second.alternates());
        assertArrayEquals(new int[]{4, 2, 2, 3, 4, 5, 2, 4}, second.format("GT").integers());
    }

    @Test void preservesBareContigAndExtendedStringLengthsAcrossBgzfBlocks() throws IOException {
        var text = new StringBuilder(HEADER.replace("chr20", "7"));
        var ids = new ArrayList<String>();
        for (int size : new int[]{14, 15, 127, 128, 32767, 32768}) {
            String id = "x".repeat(size);
            ids.add(id);
            text.append("7\t").append(size).append('\t').append(id)
                    .append("\tA\tC\t.\t.\t.\tGT\t0/0\t0/1\t1|0\t1|1\n");
        }
        var decoded = new ArrayList<String>();
        var report = ShapeitBcf.read(encode(text.toString()), ShapeitBcf.Limits.defaults(), row -> {
            assertEquals("7", row.contig());
            decoded.add(row.id());
        }, () -> { });
        assertTrue(report.bgzfBlocks() > 1);
        assertEquals(ids, decoded);
    }

    @Test void rejectsOtherHeadersAndEmptyScaffolds() {
        for (String text : List.of("", HEADER, HEADER.replace("chr20", "chrX") + FIRST,
                HEADER.replace("Genotype", "Depth") + FIRST, HEADER.replace("\ta\td", "\ta\ta") + FIRST)) {
            assertThrows(IOException.class, () -> encode(text));
            assertFalse(Files.exists(dir.resolve("scaffold.bcf")));
        }
    }

    @Test void rejectsMalformedRowsAndRemovesPartialOutput() {
        for (String row : List.of(FIRST, SECOND.replace("chr20", "20"), SECOND.replace("90", "2147483648"),
                SECOND.replace("\tTG\t", "\tTG,G\t"), SECOND.replace("\tGT\t", "\tGT:DP\t"),
                SECOND.replace("\t.\t.\t.\t", "\t.\tPASS\t.\t"), SECOND.replace("1/0", "./0"),
                SECOND.replace("1/0", "1|2"), SECOND.replace("1/0", "1:0"), SECOND.replace("\t1/0", ""))) {
            assertThrows(IOException.class, () -> encode(HEADER + FIRST + row));
            assertFalse(Files.exists(dir.resolve("scaffold.bcf")));
        }
    }

    @Test void neverOverwritesOrDeletesAnExistingDestination() throws IOException {
        Path existing = Files.writeString(dir.resolve("scaffold.bcf"), "retained");
        assertThrows(IOException.class, () -> encode(HEADER + FIRST));
        assertEquals("retained", Files.readString(existing));
    }
}
