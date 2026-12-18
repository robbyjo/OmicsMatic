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
import java.util.Map;
import java.util.Random;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class ChipZwartQcTest {
    @TempDir Path dir;
    private static final String HEADER = "sample\tcalling_mode\tn_peaks\tFRiP\tfraction_genome_coverage\n";
    private static final String META = "\tpeak1\t1500\t.\t9.80\t2e+3\t9.1234";
    private static final String A = "1\t10\t20" + META + "\t5\n";
    private final SAMFileHeader header = new SAMFileHeader();
    private final List<String> warnings = new ArrayList<>();

    ChipZwartQcTest() {
        header.setSortOrder(SAMFileHeader.SortOrder.unsorted);
        for (String ref : List.of("1", "10", "X", "MT", "GL1", "chr1"))
            header.addSequence(new SAMSequenceRecord(ref, 200_000));
    }

    private SAMRecord read(String name, int pos, String cigar, int flags) {
        var r = new SAMRecord(header);
        r.setReadName(name);
        r.setFlags(flags);
        r.setReferenceName("1");
        r.setAlignmentStart(pos);
        r.setCigarString(cigar);
        int length = r.getCigar().getReadLength();
        r.setReadString("A".repeat(length));
        r.setBaseQualityString("I".repeat(length));
        r.setMappingQuality(60);
        return r;
    }

    private SAMRecord unmapped() {
        var r = new SAMRecord(header);
        r.setReadName("unmapped");
        r.setReadUnmappedFlag(true);
        r.setReadString("AAC");
        r.setBaseQualityString("III");
        return r;
    }

    private Path bam(SAMRecord... records) {
        Path file = dir.resolve("source.bam");
        try (var writer = new SAMFileWriterFactory().makeBAMWriter(header, true, file)) {
            for (var record : records) writer.addAlignment(record);
        }
        return file;
    }

    private Path gz(String name, String data) throws IOException {
        Path file = dir.resolve(name);
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(data.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private Map<String, Long> qc(Path bam, String peaks, String blacklist) throws IOException {
        return ChipZwartQc.run(bam, Files.writeString(dir.resolve("raw.narrowPeak"), peaks),
                Files.writeString(dir.resolve("blacklist.bed"), blacklist), "IP1", "narrow", dir, warnings);
    }

    private String report() throws IOException {
        return Files.readString(dir.resolve("all_samples_FRiP_report.tsv"));
    }

    @Test void countsMappedRecordsWithAnyOverlapUsingWholeReferenceSpan() throws IOException {
        SAMRecord left = read("pair", 11, "3M", 99), right = read("pair", 18, "3M", 147);
        left.setMateReferenceName("1");
        right.setMateReferenceName("1");
        left.setMateAlignmentStart(18);
        right.setMateAlignmentStart(11);
        left.setInferredInsertSize(10);
        right.setInferredInsertSize(-10);
        var low = read("vendor", 16, "1M", 512);
        low.setMappingQuality(0);
        Path input = bam(right, left, unmapped(), read("duplicate", 11, "1M", 1024),
                read("secondary", 12, "4M", 256), read("supplementary", 17, "1M", 2048), low,
                read("splice", 6, "5M10N5M", 0), read("deletion", 6, "5M10D5M", 0),
                read("endsAtStart", 6, "2S3M3I2M2S", 0), read("startsAtEnd", 21, "2=1X", 0));
        var result = qc(input, A + "1\t17\t19" + META + "\t-1\n" + A, "1\t12\t14\n");
        assertEquals(11L, result.get("input_records"));
        assertEquals(10L, result.get("mapped_reads"));
        assertEquals(8L, result.get("reads_in_peaks"));
        assertEquals(22L, result.get("peak_bases"));
        assertEquals(3L, result.get("n_peaks"));
        assertEquals(2_945_849_067L, result.get("effective_genome_size"));
        assertEquals(HEADER + "IP1\tnarrow\t3\t0.800\t0.00000\n", report());
    }

    @Test void subtractsOverlappingMasksWithoutMovingSummitsOrAlteringRawCounts() throws IOException {
        String tail = META + "\t23\n";
        String other = META + "\t-1\n";
        String peaks = "1\t0\t50" + tail + "MT\t100\t120" + other + "X\t4\t9" + other
                + "1\t5\t10" + other + "10\t90\t94" + other + "GL1\t1\t2" + other + "chr1\t0\t4" + other;
        var result = qc(bam(read("insideMaskedBase", 1, "1M", 0)), peaks,
                "1\t13\t17\n1\t10\t13\n1\t14\t20\n1\t18\t19\n1\t26\t28\n1\t0\t7\n1\t45\t60\n");
        assertEquals(HEADER + "IP1\tnarrow\t7\t1.000\t0.00000\n", report());
        assertEquals(89L, result.get("peak_bases"));
        assertEquals(63L, result.get("retained_bases"));
        assertEquals(9L, result.get("retained_segments"));
        assertEquals(7L, result.get("blacklist_rows"));
        assertEquals("chr1\t7\t10" + tail + "chr1\t20\t26" + tail + "chr1\t28\t45" + tail
                + "MT\t100\t120" + other + "chrX\t4\t9" + other + "chr1\t7\t10" + other
                + "chr10\t90\t94" + other + "GL1\t1\t2" + other + "chr1\t0\t4" + other,
                Files.readString(dir.resolve("peaks_chr.narrowPeak")));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("Summit")));
    }

    @Test void compressedBroadPeaksRetainCoverageMultiplicityAndMetadata() throws IOException {
        String row = "1\t100\t100100" + META + "\r\n";
        var result = ChipZwartQc.run(bam(read("leftBoundary", 101, "2M", 0)),
                gz("calls", row + row), gz("mask.bed.gz", "# filter\n1\t100\t103\tregion"),
                "T", "broad", dir, warnings);
        assertEquals(HEADER + "T\tbroad\t2\t1.000\t0.00007\n", report());
        assertEquals(200_000L, result.get("peak_bases"));
        assertEquals(199_994L, result.get("retained_bases"));
        assertEquals(("chr1\t103\t100100" + META + "\n").repeat(2),
                Files.readString(dir.resolve("peaks_chr.broadPeak")));
    }

    @Test void decimalHalfTiesMatchBashPrintfRatherThanHalfUpFormatting() throws IOException {
        var reads = new SAMRecord[16];
        Arrays.setAll(reads, i -> read("read" + i, 11 + i * 10, "1M", 0));
        qc(bam(reads), A, "");
        assertEquals(HEADER + "IP1\tnarrow\t1\t0.062\t0.00000\n", report());
        assertTrue(warnings.stream().anyMatch(w -> w.contains("Empty blacklist")));
    }

    @Test void warnsOnZeroOverlapAndCompleteSubtraction() throws IOException {
        var result = qc(bam(read("outside", 1, "10M", 0)), A, "1\t0\t25\nunknown\t2\t3\n");
        assertEquals(HEADER + "IP1\tnarrow\t1\t0.000\t0.00000\n", report());
        assertEquals(0L, result.get("retained_segments"));
        assertEquals(0L, Files.size(dir.resolve("peaks_chr.narrowPeak")));
        for (var marker : List.of("No mapped alignment", "removed all", "no exact BAM contig"))
            assertTrue(warnings.stream().anyMatch(w -> w.contains(marker)), marker);
    }

    @Test void unsortedIntervalsMatchPerBaseOracle() throws IOException {
        var random = new Random(1729);
        var mask = new boolean[6000];
        var inPeak = new boolean[mask.length];
        var bed = new StringBuilder();
        var raw = new StringBuilder();
        var expected = new StringBuilder();
        for (int i = 0; i < 190; i++) {
            int start = random.nextInt(5900), end = start + random.nextInt(1, 100);
            bed.append("1\t").append(start).append('\t').append(end).append('\n');
            Arrays.fill(mask, start, end, true);
        }
        for (int i = 0; i < 300; i++) {
            int start = random.nextInt(5900), end = start + random.nextInt(1, 100);
            raw.append("1\t").append(start).append('\t').append(end).append(META).append("\t-1\n");
            Arrays.fill(inPeak, start, end, true);
            for (int pos = start; pos < end;) {
                if (mask[pos]) { pos++; continue; }
                int begin = pos;
                while (pos < end && !mask[pos]) pos++;
                expected.append("chr1\t").append(begin).append('\t').append(pos).append(META).append("\t-1\n");
            }
        }
        var reads = new SAMRecord[500];
        long hits = 0;
        for (int i = 0; i < reads.length; i++) {
            int start = random.nextInt(5900);
            reads[i] = read("read" + i, start + 1, "11M", 0);
            for (int j = start; j < start + 11; j++) {
                if (inPeak[j]) { hits++; break; }
            }
        }
        var result = qc(bam(reads), raw.toString(), bed.toString());
        assertEquals(hits, result.get("reads_in_peaks"));
        assertEquals(expected.toString(), Files.readString(dir.resolve("peaks_chr.narrowPeak")));
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "\n", "1\t0\t20\n", "1\t8\t8" + META + "\t-1\n",
            "1\t-1\t20" + META + "\t-1\n", "1\t0\t200001" + META + "\t-1\n",
            "M\t10\t20" + META + "\t5\n", "1\t10\t20" + META + "\t10\n",
            "1\t10\t20\tpeak\t200\t.\tNaN\t2\t1\t0\n", "1\t10\t20" + META + "\t-1",
            "1\t0\t1000000000000" + META + "\t0\n", A + "1\t90\t30" + META + "\t0\n"})
    void invalidOrAbsentCallsPublishNoReport(String input) {
        Path reads = bam(read("aligned", 11, "3M", 0));
        assertThrows(IOException.class, () -> qc(reads, input, "1\t10\t20\n"));
        assertNoResults();
    }

    @ParameterizedTest
    @ValueSource(strings = {"1\t0\t1\n1\t1\t1\n", "1\t10\t200001", "X\t1", "1\t\t4\n",
            "1\t-1\t4\n", "1\t1.5\t3\n", "1\t6\t4\n"})
    void invalidMaskIsRejectedBeforeWriting(String mask) {
        Path reads = bam(read("aligned", 11, "3M", 0));
        assertThrows(IOException.class, () -> qc(reads, A, mask));
        assertNoResults();
    }

    @Test void emptyAndUnmappedBamDoNotBecomeZeroFrip() {
        for (SAMRecord[] records : List.of(new SAMRecord[0], new SAMRecord[]{unmapped()})) {
            Path input = bam(records);
            var e = assertThrows(IOException.class, () -> qc(input, A, ""));
            assertTrue(e.getMessage().contains("undefined"));
            assertNoResults();
        }
    }

    @Test void truncatedBamIsRejected() throws IOException {
        Path file = bam(read("mapped", 11, "2M", 0));
        byte[] bytes = Files.readAllBytes(file);
        Files.write(file, Arrays.copyOf(bytes, bytes.length - 28));
        assertThrows(IOException.class, () -> qc(file, A, ""));
        assertNoResults();
    }

    @Test void checkModeAndSingleLineSampleId() throws IOException {
        var reads = bam(read("aligned", 11, "2M", 0));
        var peaks = Files.writeString(dir.resolve("calls"), A);
        var mask = Files.writeString(dir.resolve("mask"), "");
        for (var id : List.of(" ", "x\ty", "x\ny", "x\ry", " leading"))
            assertThrows(IOException.class, () -> ChipZwartQc.run(reads, peaks, mask, id, "narrow", dir, warnings));
        assertThrows(IOException.class, () -> ChipZwartQc.run(reads, peaks, mask, "IP", "auto", dir, warnings));
        assertNoResults();
    }

    @Test void preserveExistingReportAndDoNotCreateOtherOutput() throws IOException {
        Files.writeString(dir.resolve("all_samples_FRiP_report.tsv"), "prior\n");
        Path reads = bam(read("aligned", 11, "3M", 0));
        assertThrows(IOException.class, () -> qc(reads, A, ""));
        assertEquals("prior\n", report());
        assertFalse(Files.exists(dir.resolve("peaks_chr.narrowPeak")));
    }

    private void assertNoResults() {
        assertFalse(Files.exists(dir.resolve("all_samples_FRiP_report.tsv")));
        assertFalse(Files.exists(dir.resolve("peaks_chr.narrowPeak")));
    }
}
