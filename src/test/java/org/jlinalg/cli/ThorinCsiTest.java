/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ThorinCsiTest {
    @TempDir Path dir;

    private static String row(int position, String ref) {
        return "20\t" + position + "\trs" + position + "\t" + ref + "\t"
                + (ref.length() == 1 ? "C" : "A") + "\t.\t.\t.\tGT\t0|1\t0/1\n";
    }

    private Path scaffold(String rows) throws IOException {
        Path vcf = dir.resolve("scaffold.vcf"), bcf = dir.resolve("scaffold.bcf");
        Files.writeString(vcf, """
                ##fileformat=VCFv4.2
                ##contig=<ID=20>
                ##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
                #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tchild1\tchild2
                """ + rows);
        ThorinBcfWriter.write(vcf, bcf);
        return bcf;
    }

    private GlimpseCsi.Report indexAndAudit(Path bcf) throws IOException {
        Path csi = dir.resolve("scaffold.bcf.csi");
        ThorinCsi.index(bcf, csi);
        var limits = new GlimpseCsi.Limits(1 << 20, 1 << 20, 1 << 20, 1, 64, 64, 32, 4096, 1 << 18);
        try (var audit = GlimpseCsi.open(bcf, csi, limits, () -> { })) {
            var decoded = ShapeitBcf.read(bcf, ShapeitBcf.Limits.defaults(), new ShapeitBcf.Visitor() {
                @Override public void header(ShapeitBcf.HeaderView header) throws IOException { audit.header(header); }
                @Override public void row(ShapeitBcf.Row row) throws IOException { audit.row(row); }
            }, () -> { });
            var report = audit.finish();
            assertTrue(report.complete());
            assertEquals(1, report.references());
            assertEquals(decoded.records(), report.records());
            return report;
        }
    }

    @Test void deletionSpanningLeafBoundaryIsVisibleFromEitherLeaf() throws IOException {
        Path bcf = scaffold(row(1, "A") + row(2, "A") + row(16383, "AAAA") + row(16385, "A")
                + row(536870913, "A"));
        var report = indexAndAudit(bcf);
        assertEquals(5, report.records());
        assertEquals(5, report.bins()); // Three leaves, the deletion's parent and metadata.
        assertEquals(6, report.chunks()); // Adjacent records in the first leaf share a chunk.
    }

    @Test void longRecordCrossesBgzfBlocksBeforeNextChunk() throws IOException {
        Path bcf = scaffold(row(1, "A".repeat(70000)) + row(65537, "A") + row(131073, "A"));
        var report = indexAndAudit(bcf);
        assertEquals(3, report.records());
        assertEquals(4, report.bins());
    }

    @Test void unsortedPhysicalRecordsLeaveNoPartialIndex() throws IOException {
        Path bcf = scaffold(row(100, "A") + row(200, "A"));
        byte[] bytes;
        try (var input = new BlockCompressedInputStream(bcf.toFile())) {
            bytes = input.readAllBytes();
        }
        var data = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
        int first = 9 + data.getInt(5);
        int second = first + 8 + data.getInt(first) + data.getInt(first + 4);
        assertEquals(199, data.getInt(second + 12));
        data.putInt(second + 12, 49);
        Path bad = dir.resolve("unsorted.bcf"), csi = dir.resolve("unsorted.bcf.csi");
        try (var output = new BlockCompressedOutputStream(bad.toFile())) {
            output.write(bytes);
        }
        assertThrows(IOException.class, () -> ThorinCsi.index(bad, csi));
        assertFalse(Files.exists(csi));
    }

    @Test void existingDestinationIsPreserved() throws IOException {
        Path bcf = scaffold(row(1, "A"));
        Path csi = Files.writeString(dir.resolve("scaffold.bcf.csi"), "original");
        assertThrows(IOException.class, () -> ThorinCsi.index(bcf, csi));
        assertEquals("original", Files.readString(csi));
    }
}
