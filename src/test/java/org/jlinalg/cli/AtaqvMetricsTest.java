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
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AtaqvMetricsTest {
    @TempDir Path dir;

    private SAMFileHeader header() {
        var h = new SAMFileHeader();
        h.addSequence(new SAMSequenceRecord("chr1", 10000));
        h.addSequence(new SAMSequenceRecord("chrM", 10000));
        return h;
    }

    private SAMRecord read(SAMFileHeader h, String name, int start, int flags, int mapq, int insert) {
        var r = new SAMRecord(h);
        r.setReadName(name);
        r.setFlags(flags);
        r.setReferenceName("chr1");
        r.setAlignmentStart(start);
        r.setCigarString("10M");
        r.setMappingQuality(mapq);
        r.setMateReferenceName("chr1");
        r.setMateAlignmentStart(start + 100);
        r.setInferredInsertSize(insert);
        r.setReadString("AAAAAAAAAA");
        r.setBaseQualityString("IIIIIIIIII");
        return r;
    }

    private Path bam(String name, SAMFileHeader header, SAMRecord... records) {
        Path path = dir.resolve(name);
        try (var writer = new SAMFileWriterFactory().makeBAMWriter(header, true, path.toFile())) {
            for (var r : records) writer.addAlignment(r);
        }
        return path;
    }

    private static Map<String, String> firstRow(Path tsv) throws IOException {
        var lines = Files.readAllLines(tsv);
        String[] names = lines.get(0).split("\t"), values = lines.get(1).split("\t");
        assertEquals(names.length, values.length);
        var row = new HashMap<String, String>();
        for (int i = 0; i < names.length; i++) row.put(names[i], values[i]);
        return row;
    }

    @Test void originalDiagnosticOrderingIsDistinctFromIndexedTssFilter() throws Exception {
        var h = header();
        var autosomes = AtaqvMetrics.autosomes("human", null);
        var qc = read(h, "bad", 31, 99 | 512, 60, 80);
        var rf = read(h, "rf", 41, 83, 60, 100);
        var good = read(h, "good", 51, 99, 30, 80);
        var duplicate = read(h, "dupe", 81, 99 | 1024, 30, 200);
        var poor = read(h, "low", 101, 99, 29, 185);
        var distant = read(h, "distant", 121, 97, 60, 400);
        var improper = read(h, "improper", 151, 97, 60, 180);
        assertTrue(AtaqvMetrics.isHqaa(qc, autosomes));
        assertTrue(AtaqvMetrics.isHqaa(rf, autosomes));
        assertFalse(AtaqvMetrics.isHqaa(duplicate, autosomes));
        assertFalse(AtaqvMetrics.isHqaa(poor, autosomes));
        Path input = bam("qc.bam", h, qc, rf, good, duplicate, poor, distant, improper);
        var result = AtaqvMetrics.collect(input, null, List.of(), autosomes, "chrM", "pooled", true);
        result.write(dir, Double.NaN);
        var m = firstRow(dir.resolve("metrics.tsv"));
        assertEquals("7", m.get("total_reads"));
        assertEquals("1", m.get("qcfailed_reads"));
        assertEquals("1", m.get("rf_reads"));
        assertEquals("3", m.get("total_autosomal_reads"));
        assertEquals("1", m.get("duplicate_autosomal_reads"));
        assertEquals("1", m.get("hqaa"));
        assertEquals("1", m.get("hqaa_tf_count"));
        assertEquals("200", m.get("maximum_proper_pair_fragment_size"));
        assertEquals("1", m.get("reads_with_mate_too_distant"));
        assertEquals("1", m.get("reads_mapped_and_paired_but_improperly"));
        assertEquals("NA", m.get("frip"));
        assertEquals("NA", m.get("tss_enrichment"));
    }

    @Test void peakAssignmentsPreserveMultipleHitsAndAbuttingCandidateTermination() throws Exception {
        var h = header();
        Path peaks = dir.resolve("peaks.bed");
        Files.writeString(peaks, "chr1\t10\t20\tfirst\nchr1\t20\t30\tabut\nchr1\t21\t35\tnested\nchr1\t105\t110\tmask\nchrM\t1\t10\tmito\n");
        Path excluded = dir.resolve("blacklist.bed");
        Files.writeString(excluded, "chr1\t107\t109\n");
        // First read touches [10,20) on its left and the original stops before the two true peaks.
        var a = read(h, "boundary", 21, 99, 60, 80);
        var b = read(h, "overlap", 23, 99, 60, 80);
        var c = read(h, "dup", 23, 99 | 1024, 60, 80);
        Path input = bam("features.bam", h, a, b, c);
        var result = AtaqvMetrics.collect(input, peaks, List.of(excluded), Set.of("chr1"), "chrM", null, true);
        result.write(dir);
        var m = firstRow(dir.resolve("metrics.tsv"));
        assertEquals("features.bam", m.get("group"));
        assertEquals("3", m.get("total_peaks"));
        assertEquals("34", m.get("total_peak_territory"));
        assertEquals("2", m.get("hqaa"));
        assertEquals("2", m.get("hqaa_in_peaks"));
        assertEquals("2", m.get("ppm_in_peaks"));
        assertEquals("1", m.get("ppm_not_in_peaks"));
        assertEquals("1", m.get("duplicates_in_peaks"));
        assertEquals("1.0", m.get("frip"));
    }

    @Test void groupingReportsUndeclaredTagsAndRefusesUndefinedFallback() throws Exception {
        var h = header();
        var rg = new SAMReadGroupRecord("tag");
        rg.setSample("sample");
        h.addReadGroup(rg);
        var unknown = read(h, "r1", 10, 99, 60, 90);
        unknown.setAttribute("RG", "extra");
        var known = read(h, "r2", 20, 99, 60, 90);
        known.setAttribute("RG", "tag");
        var autosomes = Set.of("chr1");
        var grouped = AtaqvMetrics.collect(bam("tag.bam", h, unknown, known), null, List.of(), autosomes, "chrM", null, false);
        assertEquals(Set.of("tag","extra"), grouped.groups());
        assertTrue(grouped.warnings().stream().anyMatch(s -> s.contains("@RG")));
        var noTag = read(h, "r3", 30, 99, 60, 90);
        Path other = bam("no-rg.bam", h, noTag);
        var ex = assertThrows(IOException.class, () -> AtaqvMetrics.collect(other, null, List.of(), autosomes, "chrM", null, false));
        assertTrue(ex.getMessage().contains("--ignore-read-groups"));
        var pooled = AtaqvMetrics.collect(other, null, List.of(), autosomes, "chrM", "pooled", true);
        assertEquals(Set.of("pooled"), pooled.groups());
    }

    @Test void inclusiveMedianBoundsDifferFromUsualMedianAndCustomAutosomesReplaceDefaults() throws Exception {
        var h = header();
        var a = read(h, "a", 31, 99, 10, 80);
        var b = read(h, "b", 41, 99, 20, 80);
        var c = read(h, "c", 51, 99, 30, 80);
        Path custom = dir.resolve("chrom.txt");
        Files.writeString(custom, "chr1\n");
        assertEquals(Set.of("chr1"), AtaqvMetrics.autosomes("assemblage", custom));
        assertTrue(AtaqvMetrics.autosomes("worm", null).contains("chrV"));
        var result = AtaqvMetrics.collect(bam("mapq.bam", h, a, b, c), null, List.of(), Set.of("chr1"), "chrM", null, true);
        result.write(dir);
        assertEquals("25.0", firstRow(dir.resolve("metrics.tsv")).get("median_mapq"));
        assertEquals(1002, Files.readAllLines(dir.resolve("fragment-lengths.tsv")).size());
    }
}
