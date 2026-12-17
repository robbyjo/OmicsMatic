/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class AtlasBamInputTest {
    @TempDir Path tmp;
    private static final String R1 = "10x_bam_to_fastq:R1(CR:CY,UR:UY)";
    private static final String R2 = "10x_bam_to_fastq:R2(SEQ:QUAL)";
    private static final String I1 = "10x_bam_to_fastq:I1(BC:QT)";
    private static final String GROUP = "Atlas:Batch:1";

    private static SAMFileHeader header(String... ids) {
        var header = new SAMFileHeader();
        header.addSequence(new SAMSequenceRecord("chr1", 500));
        for (String id : ids) {
            var rg = new SAMReadGroupRecord(id);
            rg.setSample("Atlas");
            header.addReadGroup(rg);
        }
        header.addComment("Synthetic example");
        header.addComment(R1);
        header.addComment(R2);
        return header;
    }

    private static SAMRecord row(SAMFileHeader header, String id) {
        var r = new SAMRecord(header);
        r.setReadName(id);
        r.setReferenceName("chr1");
        r.setAlignmentStart(1);
        r.setCigarString("5M");
        r.setReadString("ACNTG");
        r.setBaseQualityString("!II~I");
        r.setAttribute("RG", GROUP);
        r.setAttribute("CR", "ACGT");
        r.setAttribute("CY", "IIII");
        r.setAttribute("UR", "NN");
        r.setAttribute("UY", "!!");
        return r;
    }

    private Path write(SAMFileHeader header, SAMRecord... records) {
        Path path = tmp.resolve("synthetic.bam");
        try (var writer = new SAMFileWriterFactory().makeBAMWriter(header, true, path)) {
            for (SAMRecord record : records) writer.addAlignment(record);
        }
        return path;
    }

    @Test void countsOnlyPrimaryRecordsAcrossLanes() throws IOException {
        var h = header(GROUP, "Atlas:Batch:002");
        var first = row(h, "foo:1");
        var second = row(h, "foo:2");
        second.setAttribute("RG", "Atlas:Batch:002");
        second.setReadNegativeStrandFlag(true);
        second.setDuplicateReadFlag(true);
        var secondary = row(h, "foo:1");
        secondary.setSecondaryAlignment(true);
        secondary.setAttribute("CR", null);
        var split = row(h, "foo:2");
        split.setSupplementaryAlignmentFlag(true);
        split.setAttribute("UY", null);
        var path = write(h, first, secondary, second, split);
        assertEquals(2, AtlasBamInput.check(path, 6));
        assertEquals(2, AtlasBamInput.check(path, 0));
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 7));
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, -1));
    }

    @Test void acceptsACompleteHeaderWithNoRecords() throws IOException {
        assertEquals(0, AtlasBamInput.check(write(header(GROUP)), 6));
    }

    @Test void optionalIndexNeedsBothTagsOnEveryRecord() throws IOException {
        var h = header(GROUP);
        h.addComment(I1);
        var r = row(h, "index");
        r.setAttribute("BC", "AA");
        r.setAttribute("QT", "II");
        assertEquals(1, AtlasBamInput.check(write(h, r), 6));
        for (String value : List.of("I", "I ", "III")) {
            r.setAttribute("QT", value);
            var path = write(h, r);
            assertThrows(IOException.class, () -> AtlasBamInput.check(path, 6));
        }
        r.setAttribute("QT", null);
        var path = write(h, r);
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 6));
    }

    @ParameterizedTest
    @ValueSource(strings = {"CR", "CY", "UR", "UY", "RG"})
    void refusesMissingTagsEvenOnLastRecord(String key) {
        var h = header(GROUP);
        var bad = row(h, "second");
        bad.setAttribute(key, null);
        var path = write(h, row(h, "first"), bad);
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 0));
    }

    @Test void invalidTagsAndMissingQualitiesAreRejected() {
        var h = header(GROUP);
        for (var value : List.of(42, "ACT", "AA?T", "AAAAA")) {
            var bad = row(h, "bad");
            bad.setAttribute("CR", value);
            var path = write(h, bad);
            assertThrows(IOException.class, () -> AtlasBamInput.check(path, 0));
        }
        var bad = row(h, "missing");
        bad.setBaseQualities(SAMRecord.NULL_QUALS);
        var path = write(h, bad);
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 6));
    }

    @Test void rejectsPairedRecordsAndUnrecognizedGroups() {
        var h = header(GROUP);
        var paired = row(h, "paired");
        paired.setReadPairedFlag(true);
        paired.setFirstOfPairFlag(true);
        paired.setMateUnmappedFlag(true);
        var path = write(h, paired);
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 6));
        var unknown = row(h, "unknown");
        unknown.setAttribute("RG", "Other:3");
        write(h, unknown);
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 6));
    }

    @ParameterizedTest
    @ValueSource(strings = {"../other:1", "a/b:1", "a\\b:1", "..:1", "NUL:1", "A.:1",
            "plain", "A:x", "A:0", "A:1000", "A:1-AB"})
    void refusesUnsafeOrAmbiguousOutputNames(String id) {
        var path = write(header(id));
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 0));
    }

    @ParameterizedTest
    @ValueSource(strings = {"Atlas:Batch:001", "Atlas_Batch:1", "atlas:batch:1", "Atlas_Batch:2"})
    void refusesFolderAndZeroPaddedLaneAliases(String id) {
        var path = write(header(GROUP, id));
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 6));
    }

    @ParameterizedTest
    @ValueSource(strings = {R1, R2, "10x_bam_to_fastq_seqnames:R1,R2,I1,../escape",
            "10x_bam_to_fastq:I2(BC:QT)", "10x_bam_to_fastq:R1(SEQ:QUAL)"})
    void rejectsDuplicateOrUnsupportedDirectives(String extra) {
        var h = header(GROUP);
        h.addComment(extra);
        var path = write(h);
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 0));
    }

    @Test void rejectsMissingGroupsAndMissingDirectives() {
        var path = write(header());
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 0));
        var h = header(GROUP);
        h.setComments(List.of(R1));
        write(h);
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 0));
    }

    @Test void rejectsTextAndTruncation() throws IOException {
        var path = write(header(GROUP));
        byte[] bytes = Files.readAllBytes(path);
        Files.write(path, java.util.Arrays.copyOf(bytes, bytes.length - 28));
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 0));
        Files.writeString(path, "@HD\tVN:1.6\n");
        assertThrows(IOException.class, () -> AtlasBamInput.check(path, 0));
    }
}
