/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class ClapCoverageTest {
    @TempDir Path dir;
    private final SAMFileHeader header = new SAMFileHeader();
    private final List<String> warnings = new ArrayList<>();

    ClapCoverageTest() {
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        header.addSequence(new SAMSequenceRecord("I", 5000));
        header.addSequence(new SAMSequenceRecord("II", 200));
    }

    private SAMRecord read(String name, int pos, String cigar, int flags) {
        var r = new SAMRecord(header);
        r.setReadName(name);
        r.setFlags(flags);
        r.setReferenceName("I");
        r.setAlignmentStart(pos);
        r.setCigarString(cigar);
        r.setMappingQuality(60);
        int length = r.getCigar().getReadLength();
        r.setReadString("A".repeat(length));
        r.setBaseQualityString("I".repeat(length));
        return r;
    }

    private Path bam(SAMRecord... records) {
        Path file = dir.resolve("input.bam");
        try (var writer = new SAMFileWriterFactory().makeBAMWriter(header, true, file)) {
            for (SAMRecord r : records) writer.addAlignment(r);
        }
        return file;
    }

    private Path bed(String text) throws IOException {
        return Files.writeString(dir.resolve("genes.bed"), text);
    }

    @Test void countEachReadOncePerWindowAndSkipSplicesAndDeletions() throws IOException {
        Path genes = bed("II\t0\t1\tother\nI\t0\t305\tA\nI\t95\t105\tB\nI\t100\t200\tC\n");
        Path reads = bam(read("splice", 91, "10M100N10M", 0), read("del", 96, "5M100D5M", 0),
                read("multi", 10, "2S4M5N4M3D3M2I2M", 16), read("edge", 301, "2=1X2=", 0),
                read("beyond", 306, "10M", 0));
        var result = ClapCoverage.run(reads, genes, dir, warnings);
        assertEquals(5L, result.get("mapped_records"));
        assertEquals(4L, result.get("reads_overlapping_windows"));
        assertEquals(8L, result.get("window_overlaps"));
        assertEquals(7L, result.get("output_rows"));
        assertEquals(List.of("chrom\tstart\tend\tgene\treads",
                "II\t0\t1\tother\t0",
                "I\t0\t100\tA\t3",
                "I\t100\t200\tA\t0",
                "I\t200\t300\tA\t2",
                "I\t300\t305\tA\t1",
                "I\t95\t105\tB\t2",
                "I\t100\t200\tC\t0"), Files.readAllLines(dir.resolve("windows.tsv")));
    }

    @Test void bothMatesCountAndUnmappedDuplicatesAndNonprimaryRecordsDoNot() throws IOException {
        SAMRecord left = read("pair", 10, "20M", 99);
        SAMRecord right = read("pair", 20, "20M", 147);
        left.setMateReferenceName("I");
        right.setMateReferenceName("I");
        left.setMateAlignmentStart(20);
        right.setMateAlignmentStart(10);
        left.setInferredInsertSize(30);
        right.setInferredInsertSize(-30);
        var unplaced = new SAMRecord(header);
        unplaced.setReadName("unplaced");
        unplaced.setReadUnmappedFlag(true);
        unplaced.setReadString("AAA");
        unplaced.setBaseQualityString("III");
        var reads = bam(right, left, unplaced, read("dup", 1, "5M", 1024),
                read("sec", 1, "5M", 256), read("sup", 1, "5M", 2048));
        Path gz = dir.resolve("genes.bed.gz");
        try (var stream = new GZIPOutputStream(Files.newOutputStream(gz))) {
            stream.write("I\t0\t100\tbody\n".getBytes(StandardCharsets.UTF_8));
        }
        var result = ClapCoverage.run(reads, gz, dir, warnings);
        assertEquals(6L, result.get("input_records"));
        assertEquals(5L, result.get("mapped_records"));
        assertEquals(2L, result.get("nonprimary_mapped_records"));
        assertEquals(1L, result.get("duplicate_primary_mapped_records"));
        assertEquals(2L, result.get("eligible_reads"));
        assertEquals(2L, result.get("window_overlaps"));
        assertTrue(Files.readString(dir.resolve("windows.tsv")).endsWith("I\t0\t100\tbody\t2\n"));
    }

    @Test void overlapSpanningSeveralIndexBinsPreservesIdenticalAndNestedBodies() throws IOException {
        var genes = bed("I\t994\t3201\ta\nI\t994\t3201\tb\nI\t2048\t2050\tc\n");
        var reads = bam(read("long", 945, "2200M", 0), read("cut", 1094, "2M", 0));
        var result = ClapCoverage.run(reads, genes, dir, warnings);
        assertEquals(47L, result.get("output_rows"));
        // The long record intersects 22 windows per outer body and one inner window.
        assertEquals(49L, result.get("window_overlaps"));
        var rows = Files.readAllLines(dir.resolve("windows.tsv"));
        assertEquals("I\t994\t1094\ta\t2", rows.get(1));
        assertEquals("I\t1094\t1194\ta\t2", rows.get(2));
        assertEquals("I\t3194\t3201\tb\t0", rows.get(46));
        assertEquals("I\t2048\t2050\tc\t1", rows.get(47));
    }

    @Test void validEmptyBamKeepsZeroRowsAndWarns() throws IOException {
        var result = ClapCoverage.run(bam(), bed("I\t4900\t5000\tterminal\n"), dir, warnings);
        assertEquals(0L, result.get("reads_overlapping_windows"));
        assertEquals(1L, result.get("output_rows"));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("No eligible reads")));
        assertTrue(Files.readString(dir.resolve("windows.tsv")).endsWith("I\t4900\t5000\tterminal\t0\n"));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "unknown\t0\t10\tA", "I\t-1\t5\tA", "I\t5\t5\tA", "I\t5\t4\tA",
            "II\t0\t201\tA", "I\t0\t2147483648\tA", "I\t0\t5", "I\t0\t3\tA\tstrand",
            "I\t0\t10\t ", "I\t0\t5\tA\nII\t7\t15\tA", "chrom\tstart\tend\tgene"})
    void rejectInvalidAnnotationsBeforeWriting(String input) throws IOException {
        var valid = bam(read("valid", 1, "5M", 0));
        var genes = bed(input);
        assertThrows(IOException.class, () -> ClapCoverage.run(valid, genes, dir, warnings));
        assertFalse(Files.exists(dir.resolve("windows.tsv")));
    }

    @Test void truncatedBamCannotPublishPrefixCounts() throws IOException {
        var file = bam(read("valid", 1, "5M", 0));
        var genes = bed("I\t0\t5000\tA\n");
        var bytes = Files.readAllBytes(file);
        Files.write(file, Arrays.copyOf(bytes, bytes.length - 28));
        assertThrows(IOException.class, () -> ClapCoverage.run(file, genes, dir, warnings));
        assertFalse(Files.exists(dir.resolve("windows.tsv")));
    }
}
