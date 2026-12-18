/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DuplexPipePairsTest {
    @TempDir Path dir;
    private final SAMFileHeader header = new SAMFileHeader();
    private static final int R1 = 99, R2 = 147;

    DuplexPipePairsTest() {
        header.setSortOrder(SAMFileHeader.SortOrder.coordinate);
        header.addSequence(new SAMSequenceRecord("chr17", 10000));
        header.addComment("original metadata");
    }

    private SAMRecord record(String name, int start, int flags, String mi, Integer as, Integer xs) {
        SAMRecord row = new SAMRecord(header);
        row.setReadName(name);
        row.setReadString("ACGT");
        row.setBaseQualityString("IIII");
        row.setFlags(flags);
        row.setReferenceIndex(0);
        row.setAlignmentStart(start);
        row.setCigarString("4M");
        row.setMappingQuality(0);
        row.setMateReferenceIndex(0);
        row.setMateAlignmentStart((flags & 0x40) != 0 ? start + 1 : start - 1);
        row.setAttribute("MI", mi);
        row.setAttribute("AS", as);
        row.setAttribute("XS", xs);
        return row;
    }

    private Path input(SAMRecord... rows) {
        Path path = dir.resolve("input.bam");
        try (var writer = new SAMFileWriterFactory().setUseAsyncIo(false).setCreateIndex(false)
                .makeBAMWriter(header, true, path)) {
            for (SAMRecord row : rows) writer.addAlignment(row);
        }
        return path;
    }

    private List<SAMRecord> output() throws IOException {
        try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                .open(dir.resolve("pairs.bam"))) {
            assertEquals(header.getComments(), reader.getFileHeader().getComments());
            assertEquals(header.getSortOrder(), reader.getFileHeader().getSortOrder());
            List<SAMRecord> result = new ArrayList<>();
            reader.forEach(result::add);
            return result;
        }
    }

    @Test void pairsCompleteInEncounterOrderAndPreserveFieldsAndAuxiliaryTags() throws Exception {
        SAMRecord a2 = record("A", 10, 163, "1", 60, null);
        SAMRecord b1 = record("B", 11, R1 | 0x400, "2", 65, 1);
        SAMRecord b2 = record("B", 12, R2 | 0x200, "2", 80, 3);
        SAMRecord a1 = record("A", 13, 83, "1", 88, 0);
        a2.setMateAlignmentStart(13);
        a1.setMateAlignmentStart(10);
        a1.setUnsignedArrayAttribute("ad", new byte[]{1, 2, (byte) 255, 4});
        b1.setAttribute("RX", "AAAA-TTTT");
        Path bam = input(a2, b1, b2, a1);
        byte[] original = Files.readAllBytes(bam);
        var counts = DuplexPipePairs.filter(bam, dir.resolve("pairs.bam"));
        assertEquals(2L, counts.get("kept_pairs"));
        assertEquals(4L, counts.get("output_records"));
        var actual = output();
        assertEquals(List.of(b1, b2, a1, a2).stream().map(SAMRecord::getSAMString).toList(),
                actual.stream().map(SAMRecord::getSAMString).toList());
        assertArrayEquals(new byte[]{1, 2, (byte) 255, 4}, actual.get(2).getUnsignedByteArrayAttribute("ad"));
        assertArrayEquals(original, Files.readAllBytes(bam));
        assertFalse(Files.exists(dir.resolve("pairs.bai")));
        assertFalse(Files.exists(dir.resolve("pairs.bam.bai")));
    }

    @Test void bothScoresMustExceedFiftyAndMissingXsMeansZero() throws Exception {
        Path bam = input(
                record("eq1", 10, R1, "A", 50, null), record("eq1", 11, R2, "A", 99, null),
                record("eq2", 12, R1, "B", 99, 1), record("eq2", 13, R2, "B", 80, 30),
                record("low", 14, R1, "C", 49, 0), record("low", 15, R2, "C", 100, 0),
                record("pass", 16, R1, "D", 51, null), record("pass", 17, R2, "D", 100, 49),
                record("neg", 18, R1, "E", 49, -2), record("neg", 19, R2, "E", Integer.MAX_VALUE, -1));
        var counts = DuplexPipePairs.filter(bam, dir.resolve("pairs.bam"));
        assertEquals(3L, counts.get("score_rejected_pairs"));
        assertEquals(List.of("pass", "pass", "neg", "neg"), output().stream().map(SAMRecord::getReadName).toList());
    }

    @Test void excludedAlignmentsCannotConsumeMatesAndOrphansDoNotNeedTags() throws Exception {
        SAMRecord unplaced = new SAMRecord(header);
        unplaced.setReadName("unplaced");
        unplaced.setReadUnmappedFlag(true);
        Path bam = input(
                record("p", 10, R1, "U", 60, null),
                record("p", 11, R2 | 0x100, null, null, null),
                record("p", 12, R2 | 0x800, null, null, null),
                record("p", 13, R2 & ~2, null, null, null),
                record("p", 14, R2, "U", 60, null),
                record("alone", 15, R1, null, null, null), unplaced);
        var counts = DuplexPipePairs.filter(bam, dir.resolve("pairs.bam"));
        assertEquals(Map.of("input_records", 7L, "unplaced_records", 1L, "excluded_flag_records", 3L,
                "orphan_records", 1L, "matched_pairs", 1L, "mi_mismatch_pairs", 0L,
                "score_rejected_pairs", 0L, "kept_pairs", 1L, "output_records", 2L), counts);
        assertEquals(List.of(10, 14), output().stream().map(SAMRecord::getAlignmentStart).toList());
    }

    @Test void compareEntireMoleculeBeforeScoresThenClearTheName() throws Exception {
        SAMRecord numeric = record("p", 13, R2, null, null, null);
        numeric.setAttribute("MI", 7);
        Path bam = input(
                record("p", 10, R1, "5/A", null, null), record("p", 11, R2, "5/B", null, null),
                record("p", 12, R1, "7", null, null), numeric,
                record("p", 14, R1, "7", 99, null), record("p", 15, R2, "7", 99, null));
        var counts = DuplexPipePairs.filter(bam, dir.resolve("pairs.bam"));
        assertEquals(2L, counts.get("mi_mismatch_pairs"));
        assertEquals(1L, counts.get("kept_pairs"));
        assertEquals(List.of(14, 15), output().stream().map(SAMRecord::getAlignmentStart).toList());
    }

    private void reject(Path bam, String reason) {
        Path out = dir.resolve("pairs.bam");
        IOException error = assertThrows(IOException.class, () -> DuplexPipePairs.filter(bam, out));
        assertTrue(error.getMessage().contains(reason), error::getMessage);
        assertFalse(Files.exists(out));
    }

    @Test void malformedCompletedPairsCannotPublishAnEarlierPassingPair() throws Exception {
        SAMRecord one = record("ok", 1, R1, "Q", 90, null), two = record("ok", 2, R2, "Q", 90, null);
        SAMRecord first = record("bad", 3, R1, "B", 1, null);
        reject(input(one, two, first, record("bad", 4, R2, null, null, null)), "MI");
        reject(input(one, two, first, record("bad", 4, R2, "B", null, null)), "AS");
        SAMRecord malformed = record("bad", 4, R2, "B", 80, null);
        malformed.setAttribute("XS", '+');
        reject(input(one, two, first, malformed), "XS");
        reject(input(one, two, first, first), "Repeated primary mate");
        try (var files = Files.list(dir)) {
            assertEquals(List.of("input.bam"), files.map(p -> p.getFileName().toString()).toList());
        }
    }

    @Test void checkPhysicalOrderDeclaredOrderAndTruncation() throws Exception {
        Path bam = dir.resolve("bad.bam");
        try (var writer = new HornetRemapBamWriter(bam, header)) {
            writer.addAlignment(record("r", 12, R2, "M", 70, 5));
            writer.addAlignment(record("r", 11, R1, "M", 70, 5));
        }
        reject(bam, "Coordinate order");
        byte[] bytes = Files.readAllBytes(bam);
        Files.write(bam, Arrays.copyOf(bytes, bytes.length - 28));
        reject(bam, "BGZF");
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        reject(input(), "coordinate-sorted");
    }

    @Test void emptyResultIsReadableAndCollisionsPreserveFiles() throws Exception {
        Path bam = input(record("r", 11, R1, "M", 65, 15), record("r", 12, R2, "M", 85, 1));
        Path result = dir.resolve("pairs.bam");
        var counts = DuplexPipePairs.filter(bam, result);
        assertEquals(0L, counts.get("kept_pairs"));
        assertTrue(output().isEmpty());
        for (Path collision : List.of(result, bam)) {
            byte[] bytes = Files.readAllBytes(collision);
            assertThrows(FileAlreadyExistsException.class, () -> DuplexPipePairs.filter(bam, collision));
            assertArrayEquals(bytes, Files.readAllBytes(collision));
        }
    }
}
