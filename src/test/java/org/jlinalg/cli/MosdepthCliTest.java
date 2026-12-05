/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MosdepthCliTest {
    @TempDir Path dir;

    private static SAMFileHeader header() {
        var header = new SAMFileHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        header.addSequence(new SAMSequenceRecord("chr1", 24));
        header.addSequence(new SAMSequenceRecord("filtered", 8));
        header.addSequence(new SAMSequenceRecord("untouched", 9));
        return header;
    }

    private static SAMRecord record(SAMFileHeader header, String name, String chrom, int start,
                                    String cigar, int flags, int mateStart) {
        var r = new SAMRecord(header);
        r.setReadName(name);
        r.setFlags(flags);
        r.setReferenceName(chrom);
        r.setAlignmentStart(start);
        r.setCigarString(cigar);
        r.setMappingQuality(60);
        int length = r.getCigar().getReadLength();
        r.setReadString("A".repeat(length));
        r.setBaseQualityString("I".repeat(length));
        if (mateStart > 0) {
            r.setMateReferenceName(chrom);
            r.setMateAlignmentStart(mateStart);
        }
        return r;
    }

    private static List<String> intervals(boolean fast, SAMRecord... records) throws IOException {
        var coverage = new MosdepthCoverage(24);
        for (var read : records) coverage.add(read, fast);
        coverage.finish();
        var rows = new ArrayList<String>();
        coverage.runs(0, 24, (a, b, depth) -> rows.add(a + "-" + b + ":" + depth));
        return rows;
    }

    @Test
    void cigarGapsAndFastReferenceSpan() throws IOException {
        var read = record(header(), "gaps", "chr1", 1, "2M1I2M2D1=1X2N1M", 0, 0);
        assertEquals(List.of("0-4:1","4-6:0","6-8:1","8-10:0","10-11:1","11-24:0"),
            intervals(false, read));
        assertEquals(List.of("0-11:1","11-24:0"), intervals(true, read));
    }

    @Test
    void overlapCorrectionFollowsSingleCigarAndSplitMateRules() throws IOException {
        var h = header();
        var first = record(h, "pair", "chr1", 1, "10M", 99, 4);
        var second = record(h, "pair", "chr1", 4, "3M", 147, 1);
        assertEquals(List.of("0-6:1","6-24:0"), intervals(false, first, second));
        assertEquals(List.of("0-3:1","3-6:2","6-10:1","10-24:0"), intervals(true, first, second));
        first.setCigarString("3M2D3M");
        second.setCigarString("6M");
        assertEquals(List.of("0-9:1","9-24:0"), intervals(false, first, second));
        first = record(h, "equal", "chr1", 2, "4M", 99, 2);
        second = record(h, "equal", "chr1", 2, "4M", 147, 2);
        assertEquals(List.of("0-1:0","1-5:1","5-24:0"), intervals(false, first, second));
        second.setSupplementaryAlignmentFlag(true);
        assertEquals(List.of("0-1:0","1-5:2","5-24:0"), intervals(false, first, second));
    }

    @Test
    void saturatedLowerMedianAndUncappedBasesAndThresholds() throws IOException {
        var coverage = new MosdepthCoverage(3);
        var r = record(header(), "deep", "chr1", 1, "1M", 0, 0);
        for (int i = 0; i < 65537; i++) coverage.add(r, false);
        coverage.finish();
        var stats = new MosdepthCoverage.RegionStats(true, new int[]{0,65536,65538});
        assertEquals(65535, stats.evaluate(coverage, 0, 1, true));
        assertEquals(1, stats.count(1));
        assertEquals(0, stats.count(2));
        assertEquals(0, stats.evaluate(coverage, 0, 2, true));
        assertEquals(2, stats.count(0));
        assertEquals(0, stats.evaluate(coverage, 1, 1, true));
        assertEquals(0, stats.count(0));
        var mean = new MosdepthCoverage.RegionStats(false, new int[0]);
        assertEquals(65537, mean.evaluate(coverage, 0, 1, true));
        assertEquals("0.12", MosdepthCli.format(.125));
        assertEquals("0.38", MosdepthCli.format(.375));
    }

    private Path bam() {
        var h = header();
        Path file = dir.resolve("human-test.bam");
        try (var writer = new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(h, true, file.toFile())) {
            writer.addAlignment(record(h, "mapped", "chr1", 1, "2M", 0, 0));
            writer.addAlignment(record(h, "duplicate", "filtered", 3, "1M", 1024, 0));
        }
        return file;
    }

    private int run(Path bam, String destination, String... extra) {
        var args = new ArrayList<>(List.of("mosdepth","coverage","--bam",bam.toString(),
            "--out",dir.resolve(destination).toString()));
        args.addAll(List.of(extra));
        return JLinAlgCli.run(args.toArray(String[]::new), System.out, System.err);
    }

    private List<String> rows(String destination, String file) throws IOException {
        try (var r = FollowupSupport.textReader(dir.resolve(destination).resolve("results").resolve(file))) {
            return r.lines().toList();
        }
    }

    @Test
    void indexedOutputAndReleaseSpecificEmptyContigs() throws IOException {
        Path bam = bam();
        Path bed = dir.resolve("targets.bed");
        Files.writeString(bed,"chr1\t3\t4\tlater\nchr1\t0\t4\tall\nchr1\t4\t4\tempty\n"
            + "filtered\t0\t8\tfiltered\nuntouched\t0\t9\tuntouched\n");
        for (String v : List.of("0.3.3","0.3.5","0.3.11")) {
            assertEquals(0, run(bam, v, "--bed",bed.toString(),"--thresholds","0,1","--version",v));
            var perBase = new ArrayList<>(List.of("chr1\t0\t2\t1","chr1\t2\t24\t0","filtered\t0\t8\t0"));
            if (v.equals("0.3.11")) perBase.add("untouched\t0\t9\t0");
            assertEquals(perBase, rows(v,"per-base.bed.gz"));
            assertEquals(List.of("chr1\t0\t4\tall\t0.50","chr1\t3\t4\tlater\t0.00",
                "chr1\t4\t4\tempty\t0.00","filtered\t0\t8\tfiltered\t0.00","untouched\t0\t9\tuntouched\t0.00"),
                rows(v,"regions.bed.gz"));
            assertEquals(List.of("#chrom\tstart\tend\tregion\t0X\t1X","chr1\t0\t4\tall\t4\t2",
                "chr1\t3\t4\tlater\t1\t0","chr1\t4\t4\tempty\t0\t0","filtered\t0\t8\tfiltered\t8\t0",
                "untouched\t0\t9\tuntouched\t0\t0"), rows(v,"thresholds.bed.gz"));
            for (String kind : List.of("per-base","regions","thresholds")) {
                assertTrue(Files.size(dir.resolve(v).resolve("results").resolve(kind+".bed.gz.csi")) > 0);
            }
        }
        assertEquals(2, run(bam,"0.3.11"));
    }

    @Test
    void fixedWindowsFlagSelectionAndLowerMedian() throws IOException {
        Path bam = bam();
        assertEquals(0, run(bam,"window","--chrom","filtered","--window","3","--stat","median",
            "--exclude-flags","0","--include-flags","1024","--per-base","false","--thresholds","1"));
        assertEquals(List.of("filtered\t0\t3\t0.00","filtered\t3\t6\t0.00","filtered\t6\t8\t0.00"),
            rows("window","regions.bed.gz"));
        assertEquals(List.of("#chrom\tstart\tend\tregion\t1X","filtered\t0\t3\tunknown\t1",
            "filtered\t3\t6\tunknown\t0","filtered\t6\t8\tunknown\t0"),rows("window","thresholds.bed.gz"));
        assertFalse(Files.exists(dir.resolve("window/results/per-base.bed.gz")));
    }

    @Test
    void failuresAndSkipsPublishNoScientificFiles() throws IOException {
        assertEquals(3, run(dir.resolve("missing.bam"),"missing"));
        Path bam = bam();
        Path invalid = dir.resolve("invalid.bed");
        Files.writeString(invalid, "chr1\t0\t100\n");
        assertEquals(2, run(bam, "invalid","--bed",invalid.toString()));
        assertEquals(3, run(bam,"edition","--version","0.0.0"));
        for (String result : List.of("invalid","missing","edition")) {
            assertFalse(Files.exists(dir.resolve(result).resolve("results")));
        }
    }
}
