/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class EuSeqAlignmentsTest {
    @TempDir Path dir;
    private static final String HEADER = "@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:c\tLN:200\n"
            + "@SQ\tSN:d\tLN:200\n@PG\tID:bwa\tPN:bwa-meme\n@CO\tkeep\tcomment\n";
    private static final String COUNTS =
            "input_records\tsecondary\tsupplementary\tunmapped\tlow_mapq\tmasked\tretained\n";

    private Path input(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name), text);
    }

    private Path gzip(String name, String text) throws IOException {
        Path file = dir.resolve(name);
        try (var stream = new GZIPOutputStream(Files.newOutputStream(file))) {
            stream.write(text.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private static String row(int flag, String chr, int pos, int q, String cigar) {
        return "id\t" + flag + "\t" + chr + "\t" + pos + "\t" + q + "\t" + cigar + "\t*\t0\t0\t*\t*\n";
    }

    private void results(String records, String counts) throws IOException {
        assertEquals(HEADER + records, Files.readString(dir.resolve("filtered.sam")));
        assertEquals(COUNTS + counts + "\n", Files.readString(dir.resolve("counts.tsv")));
    }

    @Test void mapqOnlyDoesNotExcludeOtherFlagsOrRewriteFields() throws IOException {
        String extra = "tagged\t2048\tc\t1\t10\t2S3M\t*\t0\t0\tNNacT\t!!IJI\tNM:i:0\tMD:Z:3\tSA:Z:d,1,-,5M,40,0;\n";
        String high = row(0x100, "c", 200, 255, "1M");
        String unplaced = row(4, "*", 0, 10, "*");
        String input = extra + row(0x100, "c", 5, 9, "1M") + high + row(4, "*", 0, 0, "*") + unplaced + high;
        assertEquals(4, EuSeqAlignments.filter(input("q.sam", HEADER + input), null, dir));
        results(extra + high + unplaced + high, "6\t3\t1\t2\t2\t0\t4");
    }

    @Test void unsplitReferenceSpanUsesDeletionsAndSkipsAndIgnoresClipsAndInsertions() throws IOException {
        // The only masked base on c is 1-based 11. Both gap types span that base.
        Path mask = gzip("mask.bed.gz", "# repeat\nc\t10\t11\tRNA\t0\t-\n");
        String left = row(0, "c", 1, 10, "1H3S2=3X1P4I5M2S3H");
        String right = row(16, "c", 12, 20, "2M");
        String other = row(0, "d", 11, 11, "1M");
        String sam = HEADER + row(0, "c", 1, 20, "5M15N1M") + left + row(16, "c", 9, 255, "1M3D1M")
                + row(2048, "c", 11, 20, "1M") + right + row(0, "c", 11, 9, "1M") + other;
        assertEquals(3, EuSeqAlignments.filter(gzip("gzip-without-suffix", sam), mask, dir));
        results(left + right + other, "7\t0\t1\t0\t1\t3\t3");
    }

    @Test void unstrandedUnionAndIndependentMatesEvenWhenPlacedUnmapped() throws IOException {
        Path mask = input("mask", "track name=RNA\nc\t9\t12\nc\t2\t7\nc\t2\t25\nc\t10\t11\n");
        String first = "pair\t99\tc\t3\t30\t1M\t=\t26\t24\tA\t!\n";
        String second = "pair\t147\tc\t26\t30\t1M\t=\t3\t-24\tT\t!\n";
        String placed = row(4, "c", 11, 255, "*");
        String sam = HEADER + first + second + row(16, "c", 25, 20, "1M") + placed;
        assertEquals(2, EuSeqAlignments.filter(input("both.sam", sam), mask, dir));
        results(second + placed, "4\t0\t0\t1\t0\t2\t2");
    }

    @Test void noHitsStillProducesAHeaderAndCounts() throws IOException {
        Path sam = input("empty.sam", HEADER + row(4, "*", 0, 0, "*"));
        assertEquals(0, EuSeqAlignments.filter(sam, null, dir));
        results("", "1\t0\t0\t1\t1\t0\t0");
    }

    private void rejected(String sam, String mask) throws IOException {
        Path reads = input("bad.sam", sam), intervals = mask == null ? null : input("bad.bed", mask);
        assertThrows(IOException.class, () -> EuSeqAlignments.filter(reads, intervals, dir), sam);
        assertFalse(Files.exists(dir.resolve("filtered.sam")));
        assertFalse(Files.exists(dir.resolve("counts.tsv")));
    }

    @Test void malformedSamFailsEvenOnLowQualityOrMaskedRows() throws IOException {
        String ok = row(0, "c", 2, 30, "1M");
        for (String cigar : List.of("*", "1S", "M", "1M2", "0M", "1H2M3H1M", "1M1S1M", "1Z",
                "268435456M", "999999999999M", "1M200N1M", "200D1M"))
            rejected(HEADER + ok + row(0, "c", 2, 0, cigar), "c\t0\t200\n");
        for (String bad : List.of(row(0, "c", 0, 12, "1M"), row(0, "c", 1, 256, "1M"),
                row(0, "x", 1, 10, "1M"), row(0, "c", 201, 10, "1M"), row(65536, "c", 1, 10, "1M"),
                "missing\tfields\n", "@SQ\tSN:c\tLN:200\n", ok.replace("*\t*\n", "AA\t**\n"),
                ok.replace("*\t*\n", "A\t**\n"), ok.strip() + "\tNM:i:nan\n",
                ok.strip() + "\tNM:i:1\tNM:i:2\n", ok.replace("*\t0\t0", "d\t201\t0")))
            rejected(HEADER + ok + bad, null);
        rejected(HEADER + "@SQ\tSN:c\tLN:200\n", null);
        rejected("@SQ\tSN:c\tLN:0\n", null);
        rejected("", null);
    }

    @Test void invalidBedAndOutputCollisionsAreNonDestructive() throws IOException {
        for (String mask : List.of("c\t0\t201", "c\t-1\t2", "c\t3\t3", "c\t4\t2", "x\t1\t2", "c\t1"))
            rejected(HEADER, mask);
        Path reads = input("input.sam", HEADER);
        Path counts = input("counts.tsv", "existing");
        assertThrows(FileAlreadyExistsException.class, () -> EuSeqAlignments.filter(reads, null, dir));
        assertEquals("existing", Files.readString(counts));
        assertFalse(Files.exists(dir.resolve("filtered.sam")));
        Path output = input("filtered.sam", "original");
        assertThrows(FileAlreadyExistsException.class, () -> EuSeqAlignments.filter(reads, null, dir));
        assertEquals("original", Files.readString(output));
        assertEquals("existing", Files.readString(counts));
    }
}
