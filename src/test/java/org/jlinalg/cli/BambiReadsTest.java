/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import htsjdk.samtools.SAMFileWriterFactory;
import htsjdk.samtools.SamReaderFactory;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BambiReadsTest {
    private static final String HEADER = "@HD\tVN:1.5\tSO:unsorted\n"
            + "@RG\tID:r1\tPL:ILLUMINA\tPU:flow.1\tSM:pool\tLB:pool1\tDS:run1\tCN:lab\n"
            + "@RG\tID:r2\tPL:ILLUMINA\tSM:pool\n";
    private static final String SHEET = "barcode_sequence\tbarcode_name\tlibrary_name\tsample_name\tdescription\n"
            + "ACGT\ta\tlibA\tsampleA\tdescA\nTTTT\tb\tlibB\tsampleB\tdescB\n";
    private static final String TAG_A = "\tBC:Z:ACGT\tQT:Z:IIII";
    private static final String TAG_B = "\tBC:Z:TTTT\tQT:Z:IIII";
    private static final String BODY = row("pair", 141, "r1", "\tRX:Z:AAG")
            + row("pair", 77, "r1", TAG_A) + row("other", 516, "r2", TAG_B)
            + row("nohit", 4, "r1", "\tBC:Z:NNNN\tQT:Z:!!!!");
    private static final BambiReads.Stats EXPECTED =
            new BambiReads.Stats(4, 3, Map.of("0", 1L, "a", 1L, "b", 1L));

    @TempDir Path dir;
    private final List<String> warnings = new ArrayList<>();

    private static String row(String name, int flag, String group, String tags) {
        return name + "\t" + flag + "\t*\t0\t0\t*\t*\t0\t0\tACGTN\tI5I#!\tRG:Z:" + group + tags + "\n";
    }

    private BambiBarcode sheet(BambiBarcode.Settings settings) throws IOException {
        return BambiBarcode.load(Files.writeString(dir.resolve("barcodes.tsv"), SHEET), settings);
    }

    private Path sam(String body) throws IOException {
        return Files.writeString(dir.resolve("input.sam"), HEADER + body);
    }

    @Test void emptyDictionarySamRoundTripsUnplacedCramAndExpandsReadGroups() throws IOException {
        Path input = sam(BODY), output = dir.resolve("decoded.cram");
        BambiBarcode barcode = sheet(new BambiBarcode.Settings("0.14.0"));
        assertEquals(EXPECTED, BambiReads.preflight(input, barcode, warnings));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("QNAME")));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("#0")));
        assertEquals(EXPECTED, BambiReads.process(input, output, barcode, warnings));
        BambiReads.verify(output, EXPECTED);
        try (var reader = SamReaderFactory.makeDefault().open(output); var it = reader.iterator()) {
            var header = reader.getFileHeader();
            assertTrue(header.getSequenceDictionary().isEmpty());
            assertEquals(6, header.getReadGroups().size());
            assertNull(header.getReadGroup("r1"));
            var matched = header.getReadGroup("r1#a");
            assertEquals("sampleA", matched.getSample());
            assertEquals("libA", matched.getLibrary());
            assertEquals("descA", matched.getDescription());
            assertEquals("flow.1#a", matched.getPlatformUnit());
            assertEquals("lab", matched.getSequencingCenter());
            var unmatched = header.getReadGroup("r1#0");
            assertEquals("flow.1#0", unmatched.getPlatformUnit());
            assertEquals("pool", unmatched.getSample());
            assertEquals("pool1", unmatched.getLibrary());
            assertEquals("run1", unmatched.getDescription());
            assertNull(header.getReadGroup("r2#b").getLibrary());
            assertNull(header.getReadGroup("r2#b").getDescription());
            var first = it.next();
            assertEquals("pair", first.getReadName());
            assertEquals(141, first.getFlags());
            assertEquals("ACGTN", first.getReadString());
            assertEquals("I5I#!", first.getBaseQualityString());
            assertEquals("AAG", first.getStringAttribute("RX"));
            assertNull(first.getAttribute("BC"));
            assertEquals("r1#a", first.getStringAttribute("RG"));
            var mate = it.next();
            assertEquals(77, mate.getFlags());
            assertEquals("ACGT", mate.getStringAttribute("BC"));
            assertEquals("IIII", mate.getStringAttribute("QT"));
            assertEquals("r1#a", mate.getStringAttribute("RG"));
            var other = it.next();
            assertTrue(other.getReadFailsVendorQualityCheckFlag());
            assertEquals("r2#b", other.getStringAttribute("RG"));
            assertEquals("r1#0", it.next().getStringAttribute("RG"));
            assertFalse(it.hasNext());
        }
        assertThrows(IOException.class, () -> BambiReads.preflight(output, barcode, warnings));
        var wrong = new BambiReads.Stats(4, 3, Map.of("0", 1L, "a", 2L, "b", 0L));
        assertThrows(IOException.class, () -> BambiReads.verify(output, wrong));
        byte[] full = Files.readAllBytes(output);
        Files.write(output, Arrays.copyOf(full, full.length - 1));
        assertThrows(IOException.class, () -> BambiReads.verify(output, EXPECTED));
    }

    @Test void handlesBamAndAllStudyEditionsWithoutAnIndex() throws IOException {
        Path input = sam(BODY), bam = dir.resolve("tagged.bam"), output = dir.resolve("decoded.cram");
        try (var reader = SamReaderFactory.makeDefault().open(input);
             var writer = new SAMFileWriterFactory().setCreateIndex(false).makeBAMWriter(reader.getFileHeader(), true, bam)) {
            for (var read : reader) writer.addAlignment(read);
        }
        for (String version : List.of("0.11.1", "0.11.2", "0.12.0", "0.12.1", "0.12.2", "0.13.1", "0.14.0")) {
            var barcode = sheet(new BambiBarcode.Settings(version));
            assertEquals(EXPECTED, BambiReads.preflight(bam, barcode, warnings), version);
        }
        BambiReads.process(bam, output, sheet(new BambiBarcode.Settings("0.11.1")), warnings);
        BambiReads.verify(output, EXPECTED);
        try (var files = Files.list(dir)) {
            assertFalse(files.anyMatch(p -> p.toString().endsWith(".bai") || p.toString().endsWith(".crai")));
        }
        byte[] full = Files.readAllBytes(bam);
        Files.write(bam, Arrays.copyOf(full, full.length - 1));
        var barcode = sheet(new BambiBarcode.Settings("0.14.0"));
        assertThrows(IOException.class, () -> BambiReads.preflight(bam, barcode, warnings));
    }

    @Test void firstTaggedReadDeterminesQualityForTheWholeTemplate() throws IOException {
        var barcode = sheet(new BambiBarcode.Settings("0.14.0", 0, 0, 1, true, 10));
        String low = TAG_A.replace("IIII", "!!!!");
        var good = BambiReads.preflight(sam(row("r", 77, "r1", TAG_A) + row("r", 141, "r1", low)),
                barcode, warnings);
        assertEquals(Map.of("0", 0L, "a", 1L, "b", 0L), good.assigned());
        var poor = BambiReads.preflight(sam(row("r", 77, "r1", low) + row("r", 141, "r1", TAG_A)),
                barcode, warnings);
        assertEquals(Map.of("0", 1L, "a", 0L, "b", 0L), poor.assigned());
    }

    @Test void rejectsInvalidTemplatesAndPlacedReads() throws IOException {
        var barcode = sheet(new BambiBarcode.Settings("0.14.0"));
        String r1 = row("r", 77, "r1", TAG_A);
        String r2 = row("r", 141, "r1", TAG_A);
        String single = row("s", 4, "r1", TAG_A);
        for (String body : List.of("", r1, r1 + r1, r2 + r2, r1 + r2 + r1,
                r1 + single + r2, r1 + row("z", 141, "r1", TAG_A), r1 + row("r", 141, "r2", TAG_A),
                r1 + row("r", 141, "r1", TAG_B), single + single, single.replace(TAG_A, ""),
                single.replace(TAG_A, "\tBC:i:42"), single.replace("\tRG:Z:r1", ""),
                single.replace("RG:Z:r1", "RG:Z:absent"), single.replace("I5I#!", "*"),
                single.replace("\t4\t", "\t260\t"), single.replace(TAG_A, TAG_A + "\tNM:i:0"))) {
            Path input = sam(body);
            assertThrows(IOException.class, () -> BambiReads.preflight(input, barcode, warnings), body);
        }
        Path placed = Files.writeString(dir.resolve("placed.sam"), HEADER + "@SQ\tSN:chr1\tLN:100\n"
                + "s\t0\tchr1\t1\t60\t5M\t*\t0\t0\tACGTN\tIIIII\tRG:Z:r1" + TAG_A + "\n");
        assertThrows(IOException.class, () -> BambiReads.preflight(placed, barcode, warnings));
    }

    @Test void refusesEmptyAssignedMetadataThatWouldCorruptTheHeader() throws IOException {
        var sheet = Files.writeString(dir.resolve("short.tsv"), "sequence\tname\nACGT\ta\n");
        var barcode = BambiBarcode.load(sheet, new BambiBarcode.Settings("0.14.0"));
        Path input = sam(BODY);
        assertThrows(IOException.class, () -> BambiReads.preflight(input, barcode, warnings));
    }

    @Test void failureLeavesNoPartialFileAndNeverOverwrites() throws IOException {
        var barcode = sheet(new BambiBarcode.Settings("0.14.0"));
        Path input = sam(BODY + row("incomplete", 77, "r1", TAG_A)), output = dir.resolve("out.cram");
        assertThrows(IOException.class, () -> BambiReads.process(input, output, barcode, warnings));
        assertFalse(Files.exists(output));
        Files.writeString(output, "existing");
        assertThrows(IOException.class, () -> BambiReads.process(input, output, barcode, warnings));
        assertEquals("existing", Files.readString(output));
    }
}
