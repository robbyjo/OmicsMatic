/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SamReaderFactory;
import htsjdk.samtools.TextCigarCodec;
import htsjdk.samtools.ValidationStringency;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Biobambam2ClipTest {
    @TempDir Path tmp;
    final SAMFileHeader header = new SAMFileHeader();

    Biobambam2ClipTest() {
        header.addSequence(new htsjdk.samtools.SAMSequenceRecord("chr1", 10000));
    }

    private SAMRecord unmapped(String id, String bases, String qualities) {
        var r = new SAMRecord(header);
        r.setReadName(id);
        r.setReadUnmappedFlag(true);
        r.setReadString(bases);
        r.setBaseQualityString(qualities);
        return r;
    }

    private Path bam(List<SAMRecord> records) {
        var input = tmp.resolve("input.bam").toFile();
        try (var writer = new SAMFileWriterFactory().makeBAMWriter(header, true, input)) {
            records.forEach(writer::addAlignment);
        }
        return input.toPath();
    }

    private int run(Path input, Path out) {
        var stream = new PrintStream(new ByteArrayOutputStream());
        return Biobambam2Clip.run(new String[]{"--bam", input.toString(), "--out", out.toString()}, stream, stream);
    }

    @Test void appliesLongerMarkInStoredOrientationAndRetainsPairFields() throws Exception {
        var mate1 = unmapped("pair", "AGTTACGC", "ABCDEFGH");
        mate1.setReadPairedFlag(true);
        mate1.setFirstOfPairFlag(true);
        mate1.setMateUnmappedFlag(true);
        mate1.setAttribute("as", 3);
        mate1.setAttribute("a3", 2);
        mate1.setAttribute("ah", 1);
        var mate2 = unmapped("pair", "=ACGTBVN", "*");
        mate2.setReadNegativeStrandFlag(true);
        mate2.setReadPairedFlag(true);
        mate2.setSecondOfPairFlag(true);
        mate2.setMateUnmappedFlag(true);
        mate2.setAttribute("a3", 3);
        var out = tmp.resolve("out");
        assertEquals(0, run(bam(List.of(mate1,mate2)), out));
        try (var reader = SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT)
                     .open(out.resolve("clipped.bam")); var records = reader.iterator()) {
            var first = records.next();
            assertEquals("AGTTA", first.getReadString());
            assertEquals("ABCDE", first.getBaseQualityString());
            assertEquals("CGC", first.getStringAttribute("qs"));
            assertEquals("FGH", first.getStringAttribute("qq"));
            assertEquals(3, first.getIntegerAttribute("as"));
            assertEquals(1, first.getIntegerAttribute("ah"));
            assertTrue(first.getFirstOfPairFlag());
            var second = records.next();
            assertEquals("GTBVN", second.getReadString());
            assertEquals("*", second.getBaseQualityString());
            assertEquals("=AC", second.getStringAttribute("qs"));
            assertEquals("   ", second.getStringAttribute("qq"));
            assertTrue(second.getSecondOfPairFlag());
            assertFalse(records.hasNext());
        }
    }

    @Test void clipsThroughReferenceAndQueryOperationsAndIncludesTerminalPadding() throws Exception {
        var r = Biobambam2ClipRecord.clipCigar(TextCigarCodec.decode("2H2S2I2D2M3N2=2X1P3M"),true,5);
        assertEquals("7H1M3N2=2X1P3M", r.cigar().toString());
        assertEquals(3, r.advance());
        var f = Biobambam2ClipRecord.clipCigar(TextCigarCodec.decode("5M2D3M2P1H"),false,4);
        assertEquals("4M7H", f.cigar().toString());
        assertEquals(0, f.advance());
        var exact = Biobambam2ClipRecord.clipCigar(TextCigarCodec.decode("4M1D3M"),true,4);
        assertEquals("4H1D3M", exact.cigar().toString());
        assertEquals(4, exact.advance());
    }

    @Test void protectsFullAndOneBaseRemaindersAndLeavesUntaggedRecordsAlone() throws Exception {
        var full = unmapped("full","ACGT","ABCD");
        full.setAttribute("as",4);
        var one = unmapped("one","ACGT","ABCD");
        one.setAttribute("a3",3);
        var none = unmapped("none","ACGT","ABCD");
        none.setAttribute("ah",1);
        var out = tmp.resolve("out");
        assertEquals(0,run(bam(List.of(full,one,none)),out));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("2 marked records"));
        try (var reader = SamReaderFactory.makeDefault().open(out.resolve("clipped.bam"))) {
            for (var row : reader) {
                assertEquals("ACGT",row.getReadString());
                assertNull(row.getAttribute("qs"));
            }
        }
    }

    private static int firstStoredBin(Path bam) throws Exception {
        try (var in = new java.io.DataInputStream(new htsjdk.samtools.util.BlockCompressedInputStream(bam.toFile()))) {
            in.skipNBytes(4);
            in.skipNBytes(Integer.reverseBytes(in.readInt()));
            int refs = Integer.reverseBytes(in.readInt());
            for (int i = 0; i < refs; i++) {
                in.skipNBytes(Integer.reverseBytes(in.readInt()));
                in.skipNBytes(4);
            }
            in.skipNBytes(14); // block size, reference ID, start, name length and MAPQ
            return Short.toUnsignedInt(Short.reverseBytes(in.readShort()));
        }
    }

    @Test void preservesTheInputBinWhenReverseClippingCrossesASixteenKbBoundary() throws Exception {
        var row = new SAMRecord(header);
        header.getSequence(0).setSequenceLength(100000);
        row.setReadName("cross-boundary");
        row.setReadNegativeStrandFlag(true);
        row.setReferenceIndex(0);
        row.setAlignmentStart(16382);
        row.setReadString("AACCGGTTAC");
        row.setBaseQualityString("ABCDEFGHIJ");
        row.setCigarString("10M");
        row.setAttribute("a3",4);
        Path input = bam(List.of(row)), out = tmp.resolve("out");
        assertEquals(585, firstStoredBin(input));
        assertEquals(0, run(input, out));
        Path clipped = out.resolve("clipped.bam");
        assertEquals(firstStoredBin(input), firstStoredBin(clipped));
        try (var reader = SamReaderFactory.makeDefault().open(clipped)) {
            var result = reader.iterator().next();
            assertEquals(16386, result.getAlignmentStart());
            assertEquals("4H6M", result.getCigarString());
        }
    }

    @Test void acceptsBamWithAnAuthenticCsiCompanion() throws Exception {
        var row = unmapped("read","ACGT","BCDE");
        row.setAttribute("as",2);
        Path input = bam(List.of(row)), out = tmp.resolve("out");
        // samtools index -c, one 10-kb reference, zero aligned reads and one unplaced read.
        String csi = "H4sIBAAAAAAA/wYAQkMCACUAcw72ZORjQABGNBoA2s8/QiAAAAAfiwgEAAAAAAD/BgBCQwIAGwADAAAAAAAAAAAA";
        Files.write(Path.of(input + ".csi"), java.util.Base64.getDecoder().decode(csi));
        try (var reader = SamReaderFactory.makeDefault().open(input)) {
            assertEquals(htsjdk.samtools.SamReader.Type.BAM_CSI_TYPE, reader.type());
        }
        assertEquals(0, run(input,out));
        try (var reader = SamReaderFactory.makeDefault().open(out.resolve("clipped.bam"))) {
            var clipped = reader.iterator().next();
            assertEquals("AC",clipped.getReadString());
            assertEquals("GT",clipped.getStringAttribute("qs"));
        }
    }

    @Test void invalidTagsFailAtomicallyAndAbsentInputSkips() throws Exception {
        var valid = unmapped("valid","ACGT","ABCD");
        valid.setAttribute("as",2);
        var invalid = unmapped("overlength","ACGT","ABCD");
        invalid.setAttribute("as",5);
        var out = tmp.resolve("bad");
        assertEquals(2,run(bam(List.of(valid,invalid)),out));
        assertFalse(Files.exists(out.resolve("clipped.bam")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Restore the original find-tagged BAM"));
        var miss = tmp.resolve("miss");
        assertEquals(3,run(tmp.resolve("missing.bam"),miss));
        assertTrue(Files.readString(miss.resolve("WARNINGS.md")).contains("SKIP3"));
    }
}
