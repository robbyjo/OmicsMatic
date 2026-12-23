/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class GenotypeComparisonTest {
    @TempDir Path dir;
    private static final String TABLE = "cohort\twt\thetero\thomo\nA\t628\t605\t131\nB\t810\t694\t150\nC\t781\t128\t14\n";
    private static final String CASES = "tumor_id\tgdel\nA\twt\nB\thetero\nC\thomo\nD\twt\nE\thetero\n";
    private static final String SCORES = "tumor_id\tv3_2\tv3_13\nC\t10\t10\nE\t0\t19\nD\t19\t0\nA\t2\t0\nB\t1\t0\n";
    private final ByteArrayOutputStream log = new ByteArrayOutputStream();

    private int run(String data, String source, String... options) throws Exception {
        Path input = dir.resolve("input.tsv");
        if (data != null) Files.writeString(input, data);
        var args = new ArrayList<>(List.of("genotype-compare", "--source", source,
                "--input", input.toString(), "--out", dir.resolve("output").toString()));
        Collections.addAll(args, options);
        var stream = new PrintStream(log);
        return StudyStatsCli.run(args.toArray(String[]::new), stream, stream);
    }

    private int ranks(String scores, int size) throws Exception {
        Path file = Files.writeString(dir.resolve("scores.tsv"), scores);
        return run(CASES, "signatures", "--scores", file.toString(), "--bin-size", String.valueOf(size));
    }

    private String data(String file) throws IOException {
        return Files.readString(dir.resolve("output").resolve(file)).replace("\r", "");
    }

    private void rejected(int status) throws IOException {
        assertTrue(data("WARNINGS.md").contains(status == 3 ? "SKIP3" : "FAIL2"));
        try (var files = Files.list(dir.resolve("output"))) {
            assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv") || p.toString().endsWith(".svg")));
        }
    }

    @Test void publishedComparisonsAndRareTail() throws Exception {
        assertEquals(0, run(TABLE, "counts", "--index", "A", "--top-wt", "3", "--top-carriers", "27"));
        String[] cohort = data("frequencies.tsv").lines().toList().get(1).split("\t");
        assertEquals("736", cohort[8]);
        assertEquals(736/1364.0, Double.parseDouble(cohort[9]));
        assertEquals("867", cohort[10]);
        assertEquals(867/2728.0, Double.parseDouble(cohort[12]));
        var tests = data("comparisons.tsv").lines().toList();
        assertEquals(0.27597725735101336, Double.parseDouble(tests.get(1).split("\t")[4]), 1e-13);
        assertEquals(1.35711815837128e-76, Double.parseDouble(tests.get(2).split("\t")[4]), 1e-88);
        assertEquals(13, data("cells.tsv").lines().count());
        assertTrue(data("enrichment.tsv").contains("SUPPLIED_COUNTS\t3\t27\t625\t709"));
        assertEquals(0.000025847044106, Double.parseDouble(data("enrichment.tsv").lines().toList().get(1).split("\t")[7]), 1e-14);
    }

    @Test void tiedBoundaryUsesScoreOrderAndKeepsLastBin() throws Exception {
        assertEquals(0, ranks(SCORES, 2));
        var bins = data("bins.tsv").lines().toList();
        assertEquals(4, bins.size());
        assertTrue(bins.get(1).startsWith("1\t1\t2\t2\t20.0\t19.0\t0\t1\t1\t"));
        assertTrue(bins.get(1).endsWith("\ttrue"));
        assertTrue(bins.get(3).contains("3\t5\t5\t1\t"));
        assertTrue(data("enrichment.tsv").contains("MATCHED_SCORES\t0\t2\t2\t1"));
        assertTrue(data("bins.svg").contains("Ranks 5-5"));
        assertTrue(log.toString().contains("BOUNDARY TIES"));
    }

    @Test void onePartialBinHasNoEnrichment() throws Exception {
        assertEquals(0, ranks(SCORES, 30));
        assertTrue(data("WARNINGS.md").contains("NO_REMAINDER"));
        assertFalse(Files.exists(dir.resolve("output/enrichment.tsv")));
    }

    @Test void zeroColumnDoesNotBecomeCarrierTest() throws Exception {
        String rows = "patient_id\ttumor_id\tgdel\tnormal_control\nX\tA\twt\tFALSE\nY\tNA\thetero\tTRUE\n";
        assertEquals(0, run(rows,"signatures"));
        assertTrue(data("comparisons.tsv").contains("ZERO_MARGIN"));
        assertTrue(data("WARNINGS.md").contains("RANKING SKIPPED"));
    }

    @Test void sparseAndIdentical() throws Exception {
        assertEquals(0, run("cohort\twt\thetero\thomo\nA\t1\t1\t1\nB\t1\t1\t1", "counts", "--index", "B"));
        assertTrue(data("comparisons.tsv").contains("B\tA\t0.0\t2\t1.0"));
        assertTrue(data("WARNINGS.md").contains("SPARSE"));
    }

    @Test void largeAlleleCountsAndUnderflow() throws Exception {
        assertEquals(0, run("cohort\twt\thetero\thomo\nA\t1\t1\t2000000000\nB\t2000000000\t1\t1", "counts", "--index", "A"));
        assertTrue(data("frequencies.tsv").contains("4000000001\t4000000004"));
        assertTrue(log.toString().contains("UNDERFLOW"));
    }

    @Test void noTopContrastForFixedStatus() throws Exception {
        assertEquals(0, run("cohort\twt\thetero\thomo\nA\t0\t5\t4", "counts", "--index", "A", "--top-wt", "0", "--top-carriers", "1"));
        assertTrue(data("enrichment.tsv").contains("NA\tZERO_MARGIN"));
    }

    @Test void impossibleTop() throws Exception {
        assertEquals(2, run(TABLE, "counts", "--index", "A", "--top-wt", "629", "--top-carriers", "1"));
        rejected(2);
    }

    @Test void rejectDuplicateId() throws Exception {
        assertEquals(2, ranks(SCORES + "A\t0\t0\n", 2));
        rejected(2);
    }

    @Test void rejectUnknownIdWithoutDisclosure() throws Exception {
        assertEquals(2, ranks(SCORES.replace("B\t1", "private_person\t1"), 2));
        assertFalse(log.toString().contains("private_person"));
        rejected(2);
    }

    @Test void rejectMissingId() throws Exception {
        assertEquals(2, ranks(SCORES.replace("C\t10\t10\n", ""), 2));
        rejected(2);
    }

    @Test void rejectExcessPercent() throws Exception {
        assertEquals(2, ranks(SCORES.replace("C\t10", "C\t91"), 2));
        rejected(2);
    }

    @Test void rejectNonfinitePercent() throws Exception {
        assertEquals(2, ranks(SCORES.replace("C\t10", "C\tNaN"), 2));
        rejected(2);
    }

    @Test void duplicatePersonAcrossGroups() throws Exception {
        assertEquals(2, run("patient_id\ttumor_id\tgdel\tnormal_control\nX\tA\twt\tFALSE\nX\tNA\thetero\tTRUE", "signatures"));
        rejected(2);
    }

    @Test void explicitGenotypeRequired() throws Exception {
        assertEquals(2, run(CASES.replace("homo", "NA"), "signatures"));
        rejected(2);
    }

    @Test void badLateRow() throws Exception {
        assertEquals(2, run(TABLE + "R\t0\t-1\t5\n", "counts", "--index", "A"));
        rejected(2);
    }

    @Test void duplicatedCohort() throws Exception {
        assertEquals(2, run(TABLE + "A\t1\t1\t1\n", "counts", "--index", "A"));
        rejected(2);
    }

    @Test void changedWorkbook() throws Exception {
        assertEquals(2, run(TABLE, "p042"));
        rejected(2);
    }

    @Test void missingWorkbook() throws Exception {
        assertEquals(3, run(null, "p042"));
        rejected(3);
    }

    @Test void missingScores() throws Exception {
        assertEquals(3, run(CASES, "signatures", "--scores", dir.resolve("absent").toString()));
        rejected(3);
    }
}
