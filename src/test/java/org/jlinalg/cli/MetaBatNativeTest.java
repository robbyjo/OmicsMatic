/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.TextCigarCodec;
import java.io.OutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MetaBatNativeTest {
    @TempDir Path dir;
    private final PrintStream silent = new PrintStream(OutputStream.nullOutputStream());
    private record Read(int start, String cigar, Integer edits, int flags) {}

    private Path bam(String name, int length, Read... reads) throws Exception {
        var header = new SAMFileHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        header.addSequence(new SAMSequenceRecord("ctg", length));
        Path file = dir.resolve(name);
        try (var out = new SAMFileWriterFactory().makeBAMWriter(header, true, file)) {
            int id = 0;
            for (Read read : reads) {
                var rec = new SAMRecord(header);
                rec.setReadName("read" + ++id);
                rec.setReferenceName("ctg");
                rec.setAlignmentStart(read.start());
                rec.setCigarString(read.cigar());
                rec.setMappingQuality(60);
                rec.setFlags(read.flags());
                int n = TextCigarCodec.decode(read.cigar()).getReadLength();
                rec.setReadString("A".repeat(n));
                rec.setBaseQualityString("I".repeat(n));
                if (read.edits() != null) rec.setAttribute("NM", read.edits());
                out.addAlignment(rec);
            }
        }
        return file;
    }

    private int runDepth(String files, String output, String... opts) throws Exception {
        Path list = dir.resolve(output + ".list");
        Files.writeString(list, files);
        var args = new ArrayList<>(List.of("depth", "--bams", list.toString(), "--out", dir.resolve(output).toString()));
        args.addAll(List.of(opts));
        return MetaBatNative.run(args.toArray(String[]::new), silent, silent);
    }

    @Test void exactNinetySevenPercentAndMismatchHandlingMatchHistoricalPrecision() throws Exception {
        bam("one.bam", 100, new Read(1, "100M", 3, 0), new Read(1, "100M", 2, 0),
                new Read(1, "100M", 0, 256), new Read(1, "100M", 0, 512), new Read(1, "100M", 0, 1024));
        assertEquals(0, runDepth("one.bam\n", "normal", "--include-edge-bases", "true"));
        assertEquals("ctg\t100\t1\t1\t0", Files.readAllLines(dir.resolve("normal/depth.tsv")).get(1));
        assertEquals(0, runDepth("one.bam\n", "without", "--include-edge-bases", "true", "--no-variance", "true"));
        assertEquals("ctg\t100\t0.98\t0.98", Files.readAllLines(dir.resolve("without/depth.tsv")).get(1));
    }

    @Test void trimsEachEndAndCountsSupplementaryAlignments() throws Exception {
        bam("trim.bam", 100, new Read(1, "10M", 0, 0), new Read(11, "10M", 0, 2048));
        assertEquals(0, runDepth("trim.bam\n", "trim"));
        String[] values = Files.readAllLines(dir.resolve("trim/depth.tsv")).get(1).split("\t");
        assertEquals(0.125, Double.parseDouble(values[3]));
        assertEquals(8.75 / 79, Double.parseDouble(values[4]), 0.000001);
    }

    @Test void missingEditDistancesCompleteWithAnActionableWarning() throws Exception {
        bam("nm.bam", 20, new Read(1, "5M", null, 0));
        assertEquals(0, runDepth("nm.bam\n", "nm"));
        assertTrue(Files.readString(dir.resolve("nm/WARNINGS.md")).contains("NM"));
        assertTrue(Files.readString(dir.resolve("nm/analysis-status.json")).contains("completed-with-warnings"));
    }

    @Test void unsortedBamFailsAndMissingBamSkipsWithoutPartialDepthOutput() throws Exception {
        bam("order.bam", 200, new Read(100, "10M", 0, 0), new Read(1, "10M", 0, 0));
        assertEquals(2, runDepth("order.bam\n", "unsorted"));
        assertFalse(Files.exists(dir.resolve("unsorted/depth.tsv")));
        assertTrue(Files.readString(dir.resolve("unsorted/WARNINGS.md")).contains("sorted"));
        assertEquals(3, runDepth("absent.bam\n", "missing"));
        assertFalse(Files.exists(dir.resolve("missing/depth.tsv")));
    }

    @Test void mismatchedDictionariesFailBeforePublishingTables() throws Exception {
        bam("a.bam", 40);
        bam("b.bam", 41);
        assertEquals(2, runDepth("a.bam\nb.bam\n", "different"));
        assertTrue(Files.readString(dir.resolve("different/WARNINGS.md")).contains("dictionaries"));
        assertFalse(Files.exists(dir.resolve("different/depth.tsv")));
    }

    @Test void aggregateUsesPrintedContigLengthsAndPopulationVariance() throws Exception {
        Path table = dir.resolve("depth.tsv"), list = dir.resolve("bins.txt"), result = dir.resolve("bins-result");
        Files.writeString(table, "contigName\tcontigLen\ttotalAvgDepth\tsample.bam\nc1\t1e+02\t1\t1\nc2\t300\t5\t5\n");
        Files.writeString(dir.resolve("bin one.fa"), ">c1 description\nA\n>c2\nT\n>unknown\nA\n");
        Files.writeString(dir.resolve("empty.fa"), "");
        Files.writeString(list, "bin one.fa\nempty.fa\n");
        assertEquals(0, MetaBatNative.run(new String[]{"bin-depths", "--depth", table.toString(),
                "--bins", list.toString(), "--out", result.toString()}, silent, silent));
        assertEquals(List.of("bin\ttotalLength\tAvgDepth\tStdDev", "bin one.fa\t400\t4.00\t1.73",
                "empty.fa\t0\t0.00\t0.00"), Files.readAllLines(result.resolve("bin-depths.tsv")));
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("zero length"));
    }
}
