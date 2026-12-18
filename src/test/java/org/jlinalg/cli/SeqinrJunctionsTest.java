/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class SeqinrJunctionsTest {
    @TempDir Path dir;
    private static final String A = "ENST00000000001.2", B = "ENST00000000002.4";
    private static final String LEGACY = "PrimaryGene\tSecondaryGenes\tSite1_chr\tSite1_location\tSite1_strand"
            + "\tSite2_chr\tSite2_location\tSite2_strand\tother\tS\n";
    private static final String CURRENT = "Gene_SP1\tGene_SP2\tTranscript\tStatus\tDonor\tAcceptor"
            + "\tChr_SP1\tLocation_SP1\tStrand_SP1\tChr_SP2\tLocation_SP2\tStrand_SP2"
            + "\tNearestExonBoundary_SP1\tNearestExonBoundary_SP2\tS\tother\n";
    private static final String HEADER = "cohort\tgene\ttranscript\tjunction\treads\n";
    private static final String OBS = "wrong\tNA\tchr1\t20\tNA\tchr1\t31\tNA\t99\t6\n";
    private static final String ONE = exon(A, "+", 10, 20, 1);
    private static final String TWO = ONE + exon(A, "+", 31, 50, 2);
    private final List<String> warnings = new ArrayList<>();

    private static String exon(String id, String strand, int start, int end, int ordinal) {
        return "chr1\tGENCODE\texon\t" + start + "\t" + end + "\t.\t" + strand + "\t.\t"
                + "gene_id \"ENSG1.7\"; gene_name \"ABC\"; transcript_id \"" + id + "\"; "
                + "exon_number " + ordinal + "; tag \"basic\"; tag \"other\";\n";
    }

    private Path gzip(String name, String data) throws IOException {
        Path file = dir.resolve(name);
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(data.getBytes(StandardCharsets.UTF_8));
        }
        return file;
    }

    private Map<String,Long> map(String gtf, String counts, List<String> ids, boolean absentZero) throws IOException {
        return SeqinrJunctions.map(Files.writeString(dir.resolve("in.gtf"), gtf),
                Files.writeString(dir.resolve("in.jcounts"), counts), ids, "S", "test", absentZero, dir, warnings);
    }

    private void rejects(String gtf, String counts, List<String> ids, boolean absentZero) {
        assertThrows(IOException.class, () -> map(gtf, counts, ids, absentZero));
        assertFalse(Files.exists(dir.resolve("measurements.tsv")));
        assertFalse(Files.exists(dir.resolve("mapping.tsv")));
    }

    @Test void legacyUsesExactSampleAndExonicCoordinatesIgnoringReportedGene() throws IOException {
        String gtf = "# human control\n" + exon(A, "+", 71, 99, 3) + TWO;
        String j = "# featureCounts\n" + LEGACY + OBS
                + "NA\tABC\tchr1\t50\t+\tchr1\t71\t+\t9\t0\n"
                + "ABC\tNA\tchr1\t21\tNA\tchr1\t30\tNA\t9\t8\n";
        var stats = SeqinrJunctions.map(gzip("annotation.gtf.gz", gtf), gzip("table.jcounts.gz", j),
                List.of(A), "S", "test", false, dir, warnings);
        assertEquals(HEADER + "test\tABC\t" + A + "\t1\t6\ntest\tABC\t" + A + "\t2\t0\n",
                Files.readString(dir.resolve("measurements.tsv")));
        assertEquals(1L, stats.get("unmatched_source_rows"));
        assertEquals(2L, stats.get("observed_junctions"));
        assertEquals(0L, stats.get("absent_zero_junctions"));
        assertTrue(Files.readString(dir.resolve("mapping.tsv")).contains("\t20\t31\tobserved\t3\t20\tNA\t31\tNA\t6\n"));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("unstranded")));
    }

    @Test void currentHeaderNegativeStrandTranscriptRunsRightToLeft() throws IOException {
        String gtf = exon(B, "-", 31, 50, 2) + exon(B, "-", 71, 99, 1) + exon(B, "-", 10, 20, 3);
        String prefix = "NA\tNA\tNA\tNA\tNA\tNA\tchr1\t";
        String table = CURRENT + prefix + "20\t-\tchr1\t31\t-\t0\t0\t3\t1\n"
                + prefix + "71\t-\tchr1\t50\t-\t0\t0\t17\t2\n";
        map(gtf, table, List.of(B), false);
        assertEquals(HEADER + "test\tABC\t" + B + "\t1\t17\ntest\tABC\t" + B + "\t2\t3\n",
                Files.readString(dir.resolve("measurements.tsv")));
        assertTrue(Files.readString(dir.resolve("mapping.tsv")).contains("\t-\t50\t71\tobserved\t3\t71\t-\t50\t-\t17"));
    }

    @Test void noPartialDenominatorAndNoImplicitAliases() throws IOException {
        String counts = LEGACY + OBS.replace("chr1", "1");
        rejects(TWO, counts, List.of(A), false);
        rejects(TWO, LEGACY + OBS, List.of(A.replace(".2", ".1")), true);
        rejects(TWO, LEGACY + OBS, List.of(A.substring(0, A.indexOf('.'))), true);
        rejects(TWO, LEGACY + OBS, List.of(A, A), true);
        String gtf = TWO + exon(A, "+", 71, 99, 3);
        rejects(gtf, LEGACY + OBS, List.of(A), false);
        var stats = map(gtf, LEGACY + OBS, List.of(A), true);
        assertEquals(1L, stats.get("absent_zero_junctions"));
        assertEquals(2L, stats.get("junctions"));
        assertTrue(Files.readString(dir.resolve("mapping.tsv")).contains("\t50\t71\tabsent_zero\tNA"));
        assertTrue(Files.readString(dir.resolve("measurements.tsv")).endsWith("\t2\t0\n"));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("absent_zero")));
    }

    @Test void reportsSingleExonsWithoutInventingMeasurements() throws IOException {
        var stats = map(ONE, LEGACY, List.of(A), false);
        assertEquals(1L, stats.get("single_exon_transcripts"));
        assertEquals(HEADER, Files.readString(dir.resolve("measurements.tsv")));
        var mapping = Files.readAllLines(dir.resolve("mapping.tsv"));
        assertTrue(mapping.get(1).contains("\tsingle_exon\t"));
        assertEquals(mapping.get(0).split("\t").length, mapping.get(1).split("\t").length);
        assertTrue(warnings.get(0).contains("single-exon"));
    }

    @Test void isoformsShareOneSourceRowAndPreserveRequestedOrder() throws IOException {
        String gtf = TWO + TWO.replace(A, B);
        var stats = map(gtf, LEGACY + OBS, List.of(B, A), false);
        assertEquals(1L, stats.get("matched_source_rows"));
        assertEquals(1L, stats.get("shared_junctions"));
        assertEquals(HEADER + "test\tABC\t" + B + "\t1\t6\ntest\tABC\t" + A + "\t1\t6\n",
                Files.readString(dir.resolve("measurements.tsv")));
        assertTrue(warnings.stream().anyMatch(x -> x.contains("shared")));
    }

    @Test void distinguishesOppositeStrandsAndRejectsAmbiguity() throws IOException {
        String opposite = TWO + exon(B, "-", 10, 20, 2) + exon(B, "-", 31, 50, 1);
        String plus = OBS.replace("\tNA\tchr1\t31\tNA", "\t+\tchr1\t31\t+");
        String minus = plus.replace("+", "-").replace("\t6\n", "\t21\n");
        rejects(TWO, LEGACY + OBS + plus, List.of(A), true);
        rejects(TWO, LEGACY + OBS + OBS, List.of(A), true);
        rejects(TWO, LEGACY + minus, List.of(A), true);
        rejects(TWO, LEGACY + plus.replace("31\t+", "31\t-"), List.of(A), true);
        rejects(opposite, LEGACY + OBS, List.of(A, B), true);
        map(opposite, LEGACY + minus + plus, List.of(A, B), false);
        assertEquals(HEADER + "test\tABC\t" + A + "\t1\t6\ntest\tABC\t" + B + "\t1\t21\n",
                Files.readString(dir.resolve("measurements.tsv")));
    }

    @Test void rejectsMissingSamplesAndInvalidTables() {
        for (String table : List.of(LEGACY.replace("\tS\n", "\ts\n"), LEGACY.replace("other", "S"),
                LEGACY.replace("Site1_chr", "Site1"), LEGACY + OBS.stripTrailing() + "\t9\n",
                LEGACY + OBS.replace("20\t", "0\t"), LEGACY + OBS.replace("chr1\t31\tNA", "chr1\t31\t?")))
            rejects(TWO, table, List.of(A), true);
        for (String value : List.of("-2", "1.25", "NA", "", "1e2", "2147483648", "9223372036854775808"))
            rejects(TWO, LEGACY + OBS.replace("\t6\n", "\t" + value + "\n"), List.of(A), true);
    }

    @Test void rejectsInconsistentAndMalformedExons() {
        for (String last : List.of(ONE, exon(A, "+", 19, 40, 2), exon(A, "+", 21, 30, 2),
                exon(A, "+", 33, 31, 2), exon(A, "-", 31, 50, 2), exon(A, "+", 31, 50, 3),
                exon(A, "+", 31, 50, 2).replace("ABC", "XYZ"), exon(A, "+", 31, 50, 2).replace("chr1", "1"),
                exon(A, "+", 31, 50, 2).replace("gene_name", "alias"),
                exon(A, "+", 31, 50, 2).replace("tag \"basic\"", "transcript_id \"ENST3.1\"")))
            rejects(ONE + last, LEGACY + OBS, List.of(A), true);
    }

    @Test void neverOverwritesMapping() throws IOException {
        Path file = Files.writeString(dir.resolve("mapping.tsv"), "prior");
        assertThrows(IOException.class, () -> map(TWO, LEGACY + OBS, List.of(A), false));
        assertEquals("prior", Files.readString(file));
        assertFalse(Files.exists(dir.resolve("measurements.tsv")));
    }
}
