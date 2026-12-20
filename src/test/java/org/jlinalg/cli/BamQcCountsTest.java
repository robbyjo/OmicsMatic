/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.IOException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class BamQcCountsTest {
    @TempDir Path dir;
    private final SAMFileHeader header = new SAMFileHeader();
    private final List<String> warnings = new ArrayList<>();
    private Path reference;

    @BeforeEach void setup() throws IOException {
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        header.addSequence(new SAMSequenceRecord("chr1", 5000));
        header.addSequence(new SAMSequenceRecord("1", 40));
        group("z", "sample");
        reference = Files.writeString(dir.resolve("reference.fa"),
                ">chr1 primary\n" + "ACGTN".repeat(1000) + "\n>1\tother\n" + "acgt".repeat(10));
    }

    private void group(String id, String sample) {
        var group = new SAMReadGroupRecord(id);
        group.setSample(sample);
        header.addReadGroup(group);
    }

    private SAMRecord record(String lane, String ref, int position, int flags) {
        SAMRecord read = new SAMRecord(header);
        read.setReadName("private-read-" + position);
        read.setFlags(flags);
        read.setReferenceName(ref);
        read.setAlignmentStart(position);
        read.setMateReferenceName(ref);
        read.setMateAlignmentStart(position);
        read.setReadString("ACGTACGT");
        read.setBaseQualityString("IIIIIIII");
        read.setMappingQuality(read.getReadUnmappedFlag() ? 0 : 60);
        read.setCigarString(read.getReadUnmappedFlag() ? "*" : "8M");
        read.setAttribute("RG", lane);
        return read;
    }

    private Path bam(SAMRecord... records) throws IOException {
        Path file = Files.createTempFile(dir, "reads", ".bam");
        var factory = new SAMFileWriterFactory().setCreateIndex(false).setCreateMd5File(false);
        try (var out = factory.makeBAMWriter(header, true, file)) {
            for (SAMRecord read : records) out.addAlignment(read);
        }
        return file;
    }

    private List<BamQcCounts.Lane> count(Path file) throws IOException {
        return BamQcCounts.count(file, List.of(), warnings);
    }

    private List<BamQcCounts.Lane> validated(Path file) throws IOException {
        return BamQcCounts.count(file, List.of(), warnings, reference);
    }

    @Test void preservesHeaderOrderOfCountersSortsLanesAndCountsOverlappingFlags() throws IOException {
        group("a", "sample");
        Path file = bam(record("z", "chr1", 1, 99), record("z", "chr1", 1, 147),
                record("z", "chr1", 2, 67 | 0x400), record("z", "chr1", 2, 131 | 0x400),
                record("z", "chr1", 3, 115 | 0x200), record("z", "chr1", 3, 179 | 0x200),
                record("z", "chr1", 4, 99 | 0x600), record("z", "chr1", 4, 147 | 0x600),
                record("z", "chr1", 5, 99 | 0x700), record("z", "chr1", 6, 99 | 0xe00),
                record("z", "chr1", 7, 99 | 0x900),
                record("a", "chr1", 8, 73), record("a", "chr1", 8, 133),
                record("a", "chr1", 9, 69), record("a", "chr1", 9, 137),
                record("a", "*", 0, 77), record("a", "*", 0, 141));
        List<BamQcCounts.Lane> lanes = count(file);
        assertTrue(warnings.isEmpty());
        Path output = dir.resolve("counts.tsv");
        BamQcCounts.write(lanes, output);
        String expected = "sample_id\tlane\ttotal_read_pairs\ttotal_bps\tsupplementary_alignments"
                + "\tmarked_duplicate\tQC_failed\tnot_primary_alignment\tboth_reads_unmapped"
                + "\tfirst_read_unmapped\tsecond_read_unmapped\tfirst_and_or_second_read_mapped"
                + "\tFF_RR_oriented_pairs\ttotal_proper_pairs\ttotal_proper_pairs_autosome\n"
                + "sample\ta\t3\t48\t0\t0\t0\t0\t1\t2\t2\t2\t0\t0\t0\n"
                + "sample\tz\t4\t64\t2\t4\t4\t1\t0\t0\t0\t2\t2\t4\t2\n";
        assertEquals(expected, Files.readString(output));
        assertThrows(FileAlreadyExistsException.class, () -> BamQcCounts.write(List.of(), output));
        assertEquals(expected, Files.readString(output));
    }

    @Test void mainSelectionIsExactAndUsesR1Placement() throws IOException {
        SAMRecord first = record("z", "1", 1, 69);
        first.setMateReferenceName("chr1");
        SAMRecord second = record("z", "chr1", 1, 137);
        second.setMateReferenceName("1");
        Path file = bam(first, second, record("z", "1", 2, 99), record("z", "1", 2, 147));
        var defaults = count(file).get(0).counts();
        assertEquals(1L, defaults.get("total_proper_pairs"));
        assertEquals(0L, defaults.get("total_proper_pairs_autosome"));
        assertEquals(0L, defaults.get("first_and_or_second_read_mapped"));
        var custom = BamQcCounts.count(file, List.of("1"), warnings).get(0).counts();
        assertEquals(1L, custom.get("total_proper_pairs_autosome"));
        assertEquals(2L, custom.get("first_and_or_second_read_mapped"));
        assertTrue(warnings.isEmpty());
        BamQcCounts.count(file, List.of("chr22"), warnings);
        assertFalse(warnings.isEmpty());
        assertThrows(IOException.class, () -> BamQcCounts.count(file, List.of("1", "1"), warnings));
    }

    @Test void distinguishesEmptyAndUnequalLanesAndDoesNotInferPairs() throws IOException {
        group("empty", "sample");
        Path file = bam(record("z", "chr1", 1, 99));
        var result = count(file);
        assertEquals(2, result.size());
        assertEquals(0L, result.get(0).counts().get("total_bps"));
        assertEquals(8L, result.get(1).counts().get("total_bps"));
        assertEquals(0L, result.get(1).counts().get("total_read_pairs"));
        assertEquals(2, warnings.size());
        assertThrows(IOException.class, () -> validated(file));
        warnings.clear();
        assertEquals(2, count(bam()).size());
        assertFalse(warnings.isEmpty());
    }

    @Test void missingWrongUnknownOrMixedReadGroupsCannotFallBackToFirstLane() throws IOException {
        for (Object rg : new Object[]{null, 1, "unknown"}) {
            SAMRecord read = record("z", "chr1", 1, 99);
            read.setAttribute("RG", rg);
            Path file = bam(read);
            var e = assertThrows(IOException.class, () -> count(file));
            assertFalse(e.getMessage().contains("private-read"));
        }
        group("other", "private-sample");
        var e = assertThrows(IOException.class, () -> count(bam()));
        assertFalse(e.getMessage().contains("private-sample"));
        header.setReadGroups(List.of());
        assertThrows(IOException.class, () -> count(bam()));
    }

    @ParameterizedTest
    @ValueSource(ints = {0, 1, 195})
    void rejectsAmbiguousPrimaryMateFlags(int flags) throws IOException {
        SAMRecord read = record("z", "chr1", 1, flags);
        if (flags == 0) {
            read.setMateReferenceName("*");
            read.setMateAlignmentStart(0);
        }
        Path file = bam(read);
        assertThrows(IOException.class, () -> count(file));
    }

    @Test void rejectsTruncatedOrNonBamInput() throws IOException {
        Path file = bam(record("z", "chr1", 1, 99));
        byte[] bytes = Files.readAllBytes(file);
        Files.write(file, java.util.Arrays.copyOf(bytes, bytes.length - 28));
        assertThrows(IOException.class, () -> count(file));
        assertThrows(IOException.class, () -> count(reference));
    }

    private SAMRecord mapped(int pos, int flags) {
        var read = record("z", "chr1", pos, flags);
        read.setAttribute("AS", 60);
        return read;
    }

    @Test void runtimeAllowsInternalIndelsAndTerminalClipsAndChecksNm() throws IOException {
        var first = mapped(1, 99);
        var second = mapped(1, 147);
        first.setCigarString("3M1I4M");
        first.setAttribute("NM", 1);
        second.setCigarString("4M2D4M");
        second.setAttribute("NM", 2);
        Path file = bam(first, second);
        assertEquals(count(file), validated(file));
        second.setAttribute("NM", 1);
        assertThrows(IOException.class, () -> validated(bam(first, second)));
        second.setAttribute("NM", null);
        second.setCigarString("1H1S6M1S");
        assertEquals(count(bam(first, second)), validated(bam(first, second)));
        second.setCigarString("7M1I");
        assertThrows(IOException.class, () -> validated(bam(first, second)));
        second.setCigarString("4M2N4M");
        assertThrows(IOException.class, () -> validated(bam(first, second)));
    }

    @Test void runtimeRequiresAsBeforeClippingOnEligibleReadsOnly() throws IOException {
        SAMRecord first = record("z", "1", 1, 99);
        first.setCigarString("1S7M");
        SAMRecord second = record("z", "1", 1, 147);
        second.setMappingQuality(59);
        for (Object score : new Object[]{null, -1, "60"}) {
            first.setAttribute("AS", score);
            Path file = bam(first, second);
            assertEquals(1, count(file).size());
            assertThrows(IOException.class, () -> validated(file));
        }
        first.setAttribute("AS", 0);
        assertEquals(1, validated(bam(first, second)).size());
        first.setAttribute("AS", null);
        first.setDuplicateReadFlag(true);
        second.setMappingQuality(60);
        second.setReadFailsVendorQualityCheckFlag(true);
        assertEquals(1, validated(bam(first, second)).size());
    }

    @Test void runtimeRejectsShortReadsMissingQualityAndInvalidCoordinates() throws IOException {
        SAMRecord second = mapped(1, 147);
        var first = mapped(1, 99);
        first.setReadString("ACGTACG");
        first.setBaseQualityString("IIIIIII");
        first.setCigarString("7M");
        assertEquals(15L, count(bam(first, second)).get(0).counts().get("total_bps"));
        assertThrows(IOException.class, () -> validated(bam(first, second)));
        var missing = mapped(1, 99);
        missing.setBaseQualities(SAMRecord.NULL_QUALS);
        assertThrows(IOException.class, () -> validated(bam(missing, second)));
        assertThrows(IOException.class, () -> validated(bam(mapped(2, 99), second)));
        assertThrows(IOException.class, () -> validated(bam(mapped(4994, 99), mapped(4994, 147))));
    }

    @Test void runtimeVerifiesExactDictionaryAndSequenceAlphabet() throws IOException {
        Path file = bam(mapped(1, 99), mapped(1, 147));
        for (String text : List.of(">1\nA\n>chr1\nC\n", ">chr1\nACGT\n", ">chr1\nACGTX\n",
                ">chr1\n" + "N".repeat(5000) + "\n", ">chr1\n" + "N".repeat(5000) + "\n>1\nT\n")) {
            Files.writeString(reference, text);
            assertThrows(IOException.class, () -> validated(file));
        }
        assertEquals(1, count(file).size());
    }

    @Test void runtimeChecksExactCoverageBoundaryAfterLaneSpecificWindowShifts() throws IOException {
        for (int delta : new int[]{1000, 1001, 1999, 2001})
            assertEquals(1, validated(bam(mapped(1, 99), mapped(1 + delta, 147))).size());
        assertThrows(IOException.class, () -> validated(bam(mapped(1, 99), mapped(2001, 147))));
        assertThrows(IOException.class, () -> validated(bam(mapped(1, 99), mapped(1002, 147),
                mapped(3001, 99), mapped(3001, 147))));
        group("a", "sample");
        assertEquals(2, validated(bam(mapped(1, 99), mapped(1, 147),
                record("a", "chr1", 2001, 99 | 0x200), record("a", "chr1", 2001, 147 | 0x200))).size());
    }
}
