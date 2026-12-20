/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.SAMFileHeader;
import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SAMProgramRecord;
import htsjdk.samtools.SAMReadGroupRecord;
import htsjdk.samtools.SAMRecord;
import htsjdk.samtools.SAMSequenceRecord;
import htsjdk.samtools.util.BlockCompressedOutputStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DoradoBamTest {
    @TempDir Path dir;

    private static SAMFileHeader header() {
        var h = new SAMFileHeader();
        h.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        h.addSequence(new SAMSequenceRecord("ref", 100));
        var pg = new SAMProgramRecord("basecaller");
        pg.setProgramName("dorado");
        pg.setProgramVersion("0.7.2+9ac85c65");
        h.addProgramRecord(pg);
        var rg = new SAMReadGroupRecord("group");
        rg.setSample("test");
        rg.setPlatform("ONT");
        rg.setDescription("basecall_model=" + DoradoModels.BASE + " modbase_models=" + DoradoModels.MOD + " runid=test");
        h.addReadGroup(rg);
        return h;
    }

    private static SAMRecord primary(SAMFileHeader h, String sequence, String mm, int... scores) {
        var r = new SAMRecord(h);
        r.setReadName("sensitive-read-name");
        r.setReadString(sequence);
        r.setBaseQualityString("I".repeat(sequence.length()));
        r.setReferenceName("ref");
        r.setAlignmentStart(2);
        r.setCigarString(sequence.length() + "M");
        r.setAttribute("RG", "group");
        r.setAttribute("MN", sequence.length());
        r.setAttribute("MM", mm);
        byte[] values = new byte[scores.length];
        for (int i = 0; i < scores.length; i++) values[i] = (byte) scores[i];
        r.setUnsignedArrayAttribute("ML", values);
        return r;
    }

    private Path bam(SAMFileHeader h, SAMRecord... records) throws IOException {
        Path path = Files.createTempFile(dir, "dorado-", ".bam");
        try (var out = new SAMFileWriterFactory().setUseAsyncIo(false).setCreateIndex(false)
                .makeBAMWriter(h, true, path)) {
            for (var r : records) out.addAlignment(r);
        }
        return path;
    }

    private void invalid(SAMFileHeader h, SAMRecord... records) throws IOException {
        Path input = bam(h, records);
        IOException failure = assertThrows(IOException.class, () -> DoradoBam.inspect(input));
        assertFalse(failure.getMessage().contains("sensitive-read-name"));
    }

    @Test void primaryCountsUseOriginalStrandAndUnsignedProbabilities() throws IOException {
        var h = header();
        var forward = primary(h, "AACTAGGA", "A+a?,0,1,0;", 0, 128, 255);
        var reverse = primary(h, "TTACGTTT", "A+a.,2,1;", 1, 254);
        reverse.setReadName("reverse");
        reverse.setReadNegativeStrandFlag(true);
        reverse.setAttribute("MN", null);
        var unplaced = primary(h, "AGGG", "A+a,0;", 17);
        unplaced.setReadName("unplaced");
        unplaced.setReadUnmappedFlag(true);
        unplaced.setReferenceIndex(-1);
        unplaced.setCigarString("*");
        unplaced.setAlignmentStart(0);
        var secondary = forward.deepCopy();
        secondary.setSecondaryAlignment(true);
        secondary.clearAttributes();
        var supplement = forward.deepCopy();
        supplement.setSupplementaryAlignmentFlag(true);
        Path path = bam(h, forward, secondary, reverse, supplement, unplaced);
        assertEquals(new DoradoBam.Stats(5, 3, 2, 20, 10, 6, 655), DoradoBam.inspect(path));
        invalid(h, secondary, supplement);
    }

    @Test void emptyOutputAndExplicitlyEmptyEventsAreDistinct() throws IOException {
        var h = header();
        assertEquals(new DoradoBam.Stats(0, 0, 0, 0, 0, 0, 0), DoradoBam.inspect(bam(h)));
        var none = primary(h, "CAAA", "A+a.;");
        assertEquals(new DoradoBam.Stats(1, 1, 1, 4, 3, 0, 0), DoradoBam.inspect(bam(h, none)));
        var noA = primary(h, "CCGG", "A+a?;");
        assertEquals(new DoradoBam.Stats(1, 1, 1, 4, 0, 0, 0), DoradoBam.inspect(bam(h, noA)));
    }

    @Test void checksOrderedReferenceDictionary() throws IOException {
        var h = header();
        h.addSequence(new SAMSequenceRecord("other", 45));
        Path path = bam(h);
        var ref = new LinkedHashMap<String, Integer>();
        ref.put("ref", 100);
        ref.put("other", 45);
        assertEquals(0, DoradoBam.inspect(path, ref).records());
        ref.put("other", 46);
        assertThrows(IOException.class, () -> DoradoBam.inspect(path, ref));
        ref.remove("other");
        assertThrows(IOException.class, () -> DoradoBam.inspect(path, ref));
        ref.put("chr2", 45);
        assertThrows(IOException.class, () -> DoradoBam.inspect(path, ref));
        ref.clear();
        ref.put("other", 45);
        ref.put("ref", 100);
        assertThrows(IOException.class, () -> DoradoBam.inspect(path, ref));
        Path single = bam(header());
        assertThrows(IOException.class, () -> DoradoBam.inspect(single, Map.of("missing", 100)));
        h.setSequenceDictionary(new htsjdk.samtools.SAMSequenceDictionary());
        invalid(h);
    }

    @Test void requiresCorrectVersionAndRejectsConflictingModels() throws IOException {
        var h = header();
        h.getProgramRecord("basecaller").setProgramVersion("0.7.20");
        invalid(h);
        h.setProgramRecords(List.of());
        invalid(h);
        h = header();
        h.setReadGroups(List.of());
        invalid(h);
        h = header();
        for (String ds : List.of("basecall_model=other", "modbase_models=other",
                "basecall_model=" + DoradoModels.BASE + " basecall_model=" + DoradoModels.BASE)) {
            h.getReadGroup("group").setDescription(ds);
            invalid(h);
        }
        h = header();
        h.getReadGroup("group").setPlatform("ILLUMINA");
        invalid(h);
    }

    @Test void requiresPlatformAndBothModelKeys() throws IOException {
        var h = header();
        h.getReadGroup("group").setPlatform(null);
        invalid(h);
        h = header();
        h.getReadGroup("group").setDescription(null);
        invalid(h);
        for (String ds : List.of("runid=test", "basecall_model=" + DoradoModels.BASE,
                "modbase_models=" + DoradoModels.MOD)) {
            h.getReadGroup("group").setDescription(ds);
            invalid(h);
        }
    }

    @Test void rejectsMalformedDeltasAndMultipleGroups() throws IOException {
        var h = header();
        for (String mm : List.of("A+a?,0", "A+a,,0;", "A+a.,;", "A+a,+1;", "A+a,-1;", "C+m?,0;",
                "A+a,0;A+a;", "A-a,0;", "A+a..,0;", "A+a,99999999999999999999999;", "A+a,2;"))
            invalid(h, primary(h, "AACT", mm, 255));
        invalid(h, primary(h, "AACT", "A+a,1,0;", 10, 20));
        var reverse = primary(h, "AAAA", "A+a,0;", 42);
        reverse.setReadNegativeStrandFlag(true);
        invalid(h, reverse);
    }

    @Test void requiresReadGroupAndConsistentModificationTags() throws IOException {
        var h = header();
        for (String tag : List.of("MM", "ML", "RG")) {
            var r = primary(h, "AA", "A+a,0;", 170);
            r.setAttribute(tag, null);
            invalid(h, r);
        }
        var wrong = primary(h, "AA", "A+a,0;", 128);
        wrong.setAttribute("RG", "another");
        invalid(h, wrong);
        for (Object length : List.of(3, "2", 2.0f)) {
            var r = primary(h, "AA", "A+a,0;", 255);
            r.setAttribute("MN", length);
            invalid(h, r);
        }
        var signed = primary(h, "AA", "A+a,0;", 240);
        signed.setAttribute("ML", new byte[]{-16});
        invalid(h, signed);
        invalid(h, primary(h, "AA", "A+a,0;", 1, 2));
        invalid(h, primary(h, "AA", "A+a,0,0;", 1));
        var alias = primary(h, "AA", "A+a,0;", 50);
        alias.setAttribute("Mm", "A+a,0;");
        invalid(h, alias);
    }

    @Test void rejectsDuplicateBinaryTagsBeforeDecoding() throws IOException {
        var h = header();
        var r = primary(h, "AA", "A+a,0;", 21);
        r.setAttribute("ZZ", "A+a,0;");
        Path path = bam(h, r);
        byte[] raw;
        try (var gzip = new GZIPInputStream(Files.newInputStream(path))) {
            raw = gzip.readAllBytes();
        }
        byte[] tag = {'Z', 'Z', 'Z', 'A', '+', 'a', ','};
        int offset = -1;
        for (int i = 0; i + tag.length <= raw.length; i++) {
            if (Arrays.equals(raw, i, i + tag.length, tag, 0, tag.length)) {
                offset = i;
                break;
            }
        }
        assertTrue(offset > 0);
        raw[offset] = raw[offset + 1] = 'M';
        try (var out = new BlockCompressedOutputStream(path.toFile())) {
            out.write(raw);
        }
        assertTrue(assertThrows(IOException.class, () -> DoradoBam.inspect(path)).getMessage().contains("Duplicate"));
    }

    @Test void rejectsInvalidPrimaryAlignment() throws IOException {
        var h = header();
        var r = primary(h, "AAAA", "A+a,0;", 0);
        r.setAlignmentStart(99);
        invalid(h, r);
        r.setAlignmentStart(1);
        r.setCigarString("3M");
        invalid(h, r);
    }

    @Test void rejectsMissingEofAndBadCrcInHeader() throws IOException {
        var h = header();
        Path path = bam(h, primary(h, "AA", "A+a,1;", 0));
        byte[] b = Files.readAllBytes(path);
        Files.write(path, Arrays.copyOf(b, b.length - 1));
        assertThrows(IOException.class, () -> DoradoBam.inspect(path));
        int size = 1 + (b[16] & 255) + ((b[17] & 255) << 8);
        b[size - 8] ^= 1;
        Files.write(path, b);
        assertThrows(IOException.class, () -> DoradoBam.inspect(path));
    }
}
