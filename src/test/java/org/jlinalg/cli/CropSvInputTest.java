/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class CropSvInputTest {
    @TempDir Path dir;
    private Path bam, index, ref, fai;
    private SAMFileHeader header;
    private SAMRecord record;

    @BeforeEach void setup() throws IOException {
        ref = Files.writeString(dir.resolve("ref.fa"), ">A\nACGTACGT\n");
        fai = Files.writeString(dir.resolve("ref.fa.fai"), "A\t8\t3\t8\t9\n");
        bam = dir.resolve("reads.bam");
        header = new SAMFileHeader();
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        header.addSequence(new SAMSequenceRecord("A", 8));
        record = new SAMRecord(header);
        record.setReadName("r1");
        record.setReadString("ACGT");
        record.setBaseQualityString("IIII");
        record.setReferenceName("A");
        record.setAlignmentStart(1);
        record.setMappingQuality(60);
        record.setCigarString("4M");
    }

    private void group(String id, String sample) {
        var rg = new SAMReadGroupRecord(id);
        if (sample != null) rg.setSample(sample);
        header.addReadGroup(rg);
    }

    private void write(String group) {
        if (group != null) record.setAttribute("RG", group);
        try (var out = new SAMFileWriterFactory().setCreateIndex(true).makeBAMWriter(header, true, bam.toFile())) {
            out.addAlignment(record);
        }
        index = dir.resolve("reads.bai");
        if (!Files.exists(index)) index = dir.resolve("reads.bam.bai");
        assertTrue(Files.isRegularFile(index));
    }

    private void validate() throws IOException {
        CropSvInput.validate(bam, index, ref, fai);
    }

    @Test void acceptsUnlabelledAlignmentWithoutChangingIt() throws IOException {
        write(null);
        byte[] before = Files.readAllBytes(bam);
        validate();
        assertArrayEquals(before, Files.readAllBytes(bam));
        assertThrows(IOException.class, () -> PbsvInput.validate(bam, index, ref, fai, null));
    }

    @Test void permitsGroupWithoutSampleOnlyForCropCallers() throws IOException {
        group("g1", null);
        write("g1");
        validate();
        assertThrows(IOException.class, () -> PbsvInput.validate(bam, index, ref, fai, null));
    }

    @Test void acceptsConsistentGroupsWithUntaggedRead() throws IOException {
        group("g1", "one");
        group("g2", "one");
        write(null);
        validate();
        assertThrows(IOException.class, () -> PbsvInput.validate(bam, index, ref, fai, null));
    }

    @Test void acceptsLabelledSampleInBothValidators() throws IOException {
        group("g1", "one");
        write("g1");
        validate();
        assertEquals("one", PbsvInput.validate(bam, index, ref, fai, null));
    }

    @Test void rejectsConflictingLabelsEvenWhenAGroupHasNoSample() {
        group("g1", "one");
        group("g2", null);
        group("g3", "two");
        write("g1");
        assertThrows(IOException.class, this::validate);
    }

    @Test void rejectsUnknownGroup() {
        group("g1", null);
        write("missing");
        assertThrows(IOException.class, this::validate);
    }

    @Test void stillRejectsInvalidRecordFlags() {
        group("g1", null);
        record.setFlags(0x40); // First of pair on an unpaired read.
        write("g1");
        assertThrows(IOException.class, this::validate);
    }

    @Test void rejectsStaleIndex() throws IOException {
        write(null);
        Files.write(index, new byte[]{'B','A','I',1,0,0,0,0});
        assertThrows(IOException.class, this::validate);
    }

    @Test void rejectsStaleFai() throws IOException {
        write(null);
        Files.writeString(fai, "A\t8\t4\t8\t9\n");
        assertThrows(IOException.class, this::validate);
    }

    @Test void rejectsMismatchedReferenceDictionary() throws IOException {
        write(null);
        Files.writeString(ref, ">B\nACGTACGT\n");
        Files.writeString(fai, "B\t8\t3\t8\t9\n");
        assertThrows(IOException.class, this::validate);
    }

    @Test void rejectsCompressedReference() throws IOException {
        write(null);
        byte[] original = Files.readAllBytes(ref);
        try (var out = new GZIPOutputStream(Files.newOutputStream(ref))) {
            out.write(original);
        }
        assertThrows(IOException.class, this::validate);
    }
}
