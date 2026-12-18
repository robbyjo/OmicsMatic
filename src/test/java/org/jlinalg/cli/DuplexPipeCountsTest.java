/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class DuplexPipeCountsTest {
    @TempDir Path dir;
    private static final String HEADER = "CHROM\tPOS\tREF\tALT\tREFS\tA\tC\tG\tT\tN\tDELS\tDEPTH\n";
    private static final String MATCH = "chr1\t7\tA\t1\t.\tI\n";

    private Path input(String data) throws IOException {
        return Files.writeString(dir.resolve("pileup"), data);
    }

    private Path output() { return dir.resolve("counts.tsv.gz"); }

    private String table() throws IOException {
        try (var in = new GZIPInputStream(Files.newInputStream(output()))) {
            return new String(in.readAllBytes(), StandardCharsets.US_ASCII);
        }
    }

    private byte[] gzip(String data) throws IOException {
        var bytes = new ByteArrayOutputStream();
        try (var out = new GZIPOutputStream(bytes)) {
            out.write(data.getBytes(StandardCharsets.US_ASCII));
        }
        return bytes.toByteArray();
    }

    @Test void literalDepthAndFourthFieldAreSeparate() throws IOException {
        String pileup = "chr17\t0009\tg\t016\t.,AaCcGgTtNn*#<>\t" + "A".repeat(16) + "\r\n"
                + "chr17\t10\tN\t0\t*\t*\n"
                + "chr17\t10\tN\t1\t*\t*";
        var counts = DuplexPipeCounts.count(input(pileup), output());
        assertEquals(HEADER + "chr17\t0009\tg\t016\t2\t2\t2\t2\t2\t2\t1\t10\n"
                + "chr17\t10\tN\t0\t0\t0\t0\t0\t0\t0\t1\t0\n"
                + "chr17\t10\tN\t1\t0\t0\t0\t0\t0\t0\t1\t0\n", table());
        assertEquals(Map.of("rows", 3L, "input_depth", 17L, "counted_depth", 10L,
                "depth_mismatch_rows", 2L, "zero_depth_rows", 1L, "indel_rows", 0L,
                "start_marker_rows", 0L), counts);
    }

    @Test void countIndelPayloadAndStartQualityByLiteralCharacter() throws IOException {
        // Each start quality is a character in the original Python Counter's input.
        var data = "chrX\t23\tA\t3\t^A.+12AaCcGgTtNn*#$,-2gg^*t$\t!~!\n";
        var counts = DuplexPipeCounts.count(input(data), output());
        assertEquals(HEADER + "chrX\t23\tA\t3\t2\t3\t2\t4\t3\t2\t2\t14\n", table());
        assertEquals(1L, counts.get("indel_rows"));
        assertEquals(1L, counts.get("start_marker_rows"));
        assertEquals(1L, counts.get("depth_mismatch_rows"));
    }

    @Test void compressedMembersAndRowsMayCrossBufferBoundaries() throws IOException {
        String seq = ".,g".repeat(100000);
        Path path = dir.resolve("without-extension");
        Files.write(path, gzip("chr2\t14\tC\t300000\t" + seq.substring(0, 50000)));
        Files.write(path, gzip(seq.substring(50000) + "\t" + "!".repeat(seq.length()) + "\n" + MATCH),
                StandardOpenOption.APPEND);
        var counts = DuplexPipeCounts.count(path, output());
        assertEquals(HEADER + "chr2\t14\tC\t300000\t200000\t0\t0\t100000\t0\t0\t0\t300000\n"
                + "chr1\t7\tA\t1\t1\t0\t0\t0\t0\t0\t0\t1\n", table());
        assertEquals(2L, counts.get("rows"));
        assertEquals(300001L, counts.get("input_depth"));
        assertEquals(0L, counts.get("depth_mismatch_rows"));
    }

    @Test void emptyStreamYieldsHeaderOnly() throws IOException {
        var counts = DuplexPipeCounts.count(Files.write(dir.resolve("empty"), gzip("")), output());
        assertEquals(0L, counts.get("rows"));
        assertEquals(HEADER, table());
    }

    @Test void rejectInvalidRowsAndDropPartialOutput() throws IOException {
        for (String bad : List.of("", "chr1\t8\tT\t1\t.", "chr1\t8\tT\t1\t.\t@\t2\t..\tII",
                "chr1\t0\tA\t1\t.\tI", "chr1\t1\tAC\t1\t.\tI", "chr1\t1\tC\t-1\t.\tI",
                "\t1\tC\t1\t.\tI", "chr1\t1\tC\t0\t.\t*", "chr1\t1\tC\t0\t*\tI",
                "chr1\t1\tC\t1\t^\tI", "chr1\t1\tC\t1\t.\t", "chr1\t1\tC\t1\t.\tII",
                "chr1\t1\tC\t2\t.\tII", "chr1\t1\tC\t1\t.,\tI", "chr1\t1\tC\t1\t.\t ",
                "chr1\t1\tC\t1\t.+AC\tI", "chr1\t1\tC\t1\t.-4AA\tI", "chr1\t1\tC\t1\t.+0\tI",
                "chr1\t1\tC\t1\t.+9223372036854775808A\tI", "chr1\t1\tC\t1\t?\tI")) {
            Path source = input(MATCH + bad + "\n");
            IOException e = assertThrows(IOException.class,
                    () -> DuplexPipeCounts.count(source, output()), bad);
            assertTrue(e.getMessage().contains("line 2"), e.getMessage());
            assertFalse(Files.exists(output()));
            assertEquals(MATCH + bad + "\n", Files.readString(source));
        }
    }

    @Test void checksumFailureRemovesPartialTable() throws IOException {
        byte[] data = gzip(MATCH);
        data[data.length - 8] ^= 1;
        Path source = Files.write(dir.resolve("bad.gz"), data);
        assertThrows(IOException.class, () -> DuplexPipeCounts.count(source, output()));
        assertFalse(Files.exists(output()));
    }

    @Test void neverReplaceAnExistingFile() throws IOException {
        Path source = input(MATCH);
        Files.writeString(output(), "retain");
        assertThrows(FileAlreadyExistsException.class, () -> DuplexPipeCounts.count(source, output()));
        assertThrows(FileAlreadyExistsException.class, () -> DuplexPipeCounts.count(source, source));
        assertEquals("retain", Files.readString(output()));
        assertEquals(MATCH, Files.readString(source));
    }
}
