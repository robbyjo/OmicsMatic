/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.*;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.function.Consumer;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

/** Small synthetic single-sample BAMs with literal wrapping and byte offsets. */
class PbsvInputTest {
    @TempDir Path dir;
    private Path bam, index, fasta, fai;
    private static final String FASTA = ">chr1\nACGTACGT\nACGTACGT\n>chr2\nNNNNNNNN\n";
    private static final String FAI = "chr1\t16\t6\t8\t9\nchr2\t8\t30\t8\t9\n";

    private static SAMReadGroupRecord group(String id, String sample) {
        var group = new SAMReadGroupRecord(id);
        group.setPlatform("PACBIO");
        group.setSample(sample);
        return group;
    }

    private static SAMFileHeader header() {
        SAMFileHeader h = new SAMFileHeader();
        h.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        h.addSequence(new SAMSequenceRecord("chr1", 16));
        h.addSequence(new SAMSequenceRecord("chr2", 8));
        h.addReadGroup(group("g1", "sample1"));
        h.addReadGroup(group("g2", "sample1"));
        return h;
    }

    private static SAMRecord read(SAMFileHeader h, String name, int start, String rg) {
        SAMRecord r = new SAMRecord(h);
        r.setReadName(name);
        r.setReadString("ACGT");
        r.setBaseQualityString("IIII");
        if (start == 0) r.setReadUnmappedFlag(true);
        else {
            r.setReferenceName("chr1");
            r.setAlignmentStart(start);
            r.setMappingQuality(60);
            r.setCigarString("4M");
        }
        if (rg != null) r.setAttribute("RG", rg);
        return r;
    }

    private Path write(String name, SAMFileHeader header, boolean createIndex, Consumer<SAMFileWriter> records) {
        Path path = dir.resolve(name + ".bam");
        try (var writer = new SAMFileWriterFactory().setCreateIndex(createIndex)
                .makeBAMWriter(header, true, path.toFile())) {
            if (!createIndex) writer.setSortOrderChecking(false);
            records.accept(writer);
        }
        return path;
    }

    private Path bai(String name) {
        Path shortName = dir.resolve(name + ".bai");
        return Files.exists(shortName) ? shortName : dir.resolve(name + ".bam.bai");
    }

    @BeforeEach void fixtures() throws IOException {
        fasta = Files.writeString(dir.resolve("input.fa"), FASTA);
        fai = Files.writeString(dir.resolve("input.fa.fai"), FAI);
        var h = header();
        bam = write("input", h, true, out -> {
            out.addAlignment(read(h, "first", 1, "g1"));
            out.addAlignment(read(h, "second", 1, "g2"));
            out.addAlignment(read(h, "third", 13, "g1"));
        });
        index = bai("input");
        assertTrue(Files.isRegularFile(index));
    }

    private String validate(Path bed) throws IOException {
        return PbsvInput.validate(bam, index, fasta, fai, bed);
    }

    @Test void acceptsSameSampleAcrossGroupsAndTiedStarts() throws IOException {
        assertEquals("sample1", validate(null));
        assertEquals(FASTA, Files.readString(fasta));
        assertEquals(FAI, Files.readString(fai));
    }

    @Test void acceptsCrlfWithMatchingByteOffsets() throws IOException {
        Files.writeString(fasta, FASTA.replace("\n", "\r\n"));
        Files.writeString(fai, "chr1\t16\t7\t8\t10\nchr2\t8\t34\t8\t10\n");
        assertEquals("sample1", validate(null));
    }

    @Test void acceptsSingleGroupAndUnmappedTail() throws IOException {
        var h = header();
        h.setReadGroups(List.of(group("one", "solo")));
        bam = write("single", h, true, out -> {
            out.addAlignment(read(h, "a", 2, "one"));
            SAMRecord b = read(h, "b", 5, "one");
            b.setReferenceName("chr2");
            out.addAlignment(b);
            out.addAlignment(read(h, "tail", 0, null));
        });
        index = bai("single");
        assertEquals("solo", validate(null));
    }

    @Test void acceptsCsiIndexOfTheSameSyntheticBam() throws IOException {
        // Both chr1 positions fit in one smallest bin. Carry its literal BAM chunk into CSI.
        ByteBuffer bai = ByteBuffer.wrap(Files.readAllBytes(index)).order(ByteOrder.LITTLE_ENDIAN);
        bai.position(8);
        int bins = bai.getInt();
        long first = -1, last = -1;
        for (int i = 0; i < bins; i++) {
            int bin = bai.getInt(), chunks = bai.getInt();
            for (int j = 0; j < chunks; j++) {
                long start = bai.getLong(), end = bai.getLong();
                if (bin == 4681) {
                    if (first < 0) first = start;
                    last = end;
                }
            }
        }
        assertTrue(first >= 0 && last > first);
        ByteBuffer csi = ByteBuffer.allocate(96).order(ByteOrder.LITTLE_ENDIAN);
        csi.put(new byte[]{'C','S','I',1}).putInt(14).putInt(5).putInt(0).putInt(2);
        csi.putInt(1).putInt(4681).putLong(first).putInt(1).putLong(first).putLong(last);
        csi.putInt(0).putLong(0L);
        index = dir.resolve("explicit.csi");
        try (var out = new BlockCompressedOutputStream(index.toFile())) {
            out.write(csi.array(), 0, csi.position());
        }
        assertEquals("sample1", validate(null));
    }

    @Test void acceptsBedBoundariesAndExtraColumns() throws IOException {
        Path intervals = Files.writeString(dir.resolve("repeats.bed"), "# synthetic\n\nchr1\t0\t16\tinterval\nchr2\t7\t8\n");
        assertEquals("sample1", validate(intervals));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "# empty\n", "chrX\t1\t4", "chr1 0 2", "chr1\t0", "chr2\t-1\t2",
            "chr2\t0\t9", "chr2\t1\t1", "chr2\t5\t4", "chr2\t0\t2147483648", "chr2\t1.0\t4",
            "chr1\t0\t4\nchr2\t0\t90"})
    void rejectsInvalidOrEmptyBed(String content) throws IOException {
        Path bed = Files.writeString(dir.resolve("repeats.bed"), content);
        assertThrows(IOException.class, () -> validate(bed));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "chr1\t16\t6\t8\t9\n", "chr1\t16\t6\t8\t9\nchr2\t8\t31\t8\t9\n",
            "chr1\t16\t6\t8\t9\nchr2\t8\t30\t8\t10\n", "chr1\t16\t6\t8\t9\nchr2\t8\t30\t7\t9\n",
            "chr1\t15\t6\t8\t9\nchr2\t8\t30\t8\t9\n", FAI + "chr3\t1\t38\t1\t2\n"})
    void rejectsIncompleteOrStaleFai(String contents) throws IOException {
        Files.writeString(fai, contents);
        assertThrows(IOException.class, () -> validate(null));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "ACGT\n", ">chr1\nAC\nACGT\n", ">chr1\nACGT\n>chr1\nACGT\n"})
    void rejectsInvalidFastaLayout(String text) throws IOException {
        Files.writeString(fasta, text);
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsDifferentDictionaryEvenWithMatchingFai() throws IOException {
        Files.writeString(fasta, FASTA.replace("chr2", "chrX"));
        Files.writeString(fai, FAI.replace("chr2", "chrX"));
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsDifferentContigLengthEvenWithMatchingFai() throws IOException {
        Files.writeString(fasta, FASTA.replace("NNNNNNNN", "NNNN"));
        Files.writeString(fai, FAI.replace("chr2\t8\t30\t8\t9", "chr2\t4\t30\t4\t5"));
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsMissingAndMislabelledIndex() throws IOException {
        Path original = index;
        index = dir.resolve("absent.bai");
        assertThrows(IOException.class, () -> validate(null));
        index = Files.copy(original, dir.resolve("mislabeled.csi"));
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsTruncatedIndex() throws IOException {
        Files.write(index, new byte[]{'B', 'A', 'I', 1});
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsWrongIndexEvenWithCorrectMagic() {
        var h = header();
        write("other", h, true, out -> out.addAlignment(read(h, "tail", 0, null)));
        index = bai("other");
        assertTrue(Files.isRegularFile(index));
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsBamMissingTerminator() throws IOException {
        byte[] bytes = Files.readAllBytes(bam);
        Files.write(bam, java.util.Arrays.copyOf(bytes, bytes.length - 28));
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsMultipleSamplesEvenIfOnlyOneUsed() {
        var h = header();
        h.addReadGroup(group("g3", "sample2"));
        bam = write("different", h, true, out -> out.addAlignment(read(h, "a", 2, "g1")));
        index = bai("different");
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsAbsentGroups() {
        var h = header();
        h.setReadGroups(List.of());
        bam = write("none", h, true, out -> out.addAlignment(read(h, "a", 2, null)));
        index = bai("none");
        assertThrows(IOException.class, () -> validate(null));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "missing"})
    void rejectsMissingOrUnknownMappedGroup(String rg) {
        var h = header();
        bam = write("missing", h, true, out -> out.addAlignment(read(h, "a", 2, rg.isEmpty() ? null : rg)));
        index = bai("missing");
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsNoMappedAlignments() {
        var h = header();
        bam = write("empty", h, true, out -> out.addAlignment(read(h, "tail", 0, null)));
        index = bai("empty");
        assertTrue(assertThrows(IOException.class, () -> validate(null)).getMessage().contains("no mapped"));
    }

    @Test void rejectsInconsistentSortOrderHeader() {
        var h = header();
        h.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        bam = write("unsorted", h, false, out -> out.addAlignment(read(h, "a", 4, "g1")));
        assertThrows(IOException.class, () -> validate(null));
    }

    @Test void rejectsDecreasingCoordinatesEvenWhenHeaderClaimsSorted() {
        var h = header();
        bam = write("decreasing", h, false, out -> {
            out.addAlignment(read(h, "a", 9, "g1"));
            out.addAlignment(read(h, "b", 1, "g1"));
        });
        assertTrue(assertThrows(IOException.class, () -> validate(null)).getMessage().contains("decrease"));
    }
}
