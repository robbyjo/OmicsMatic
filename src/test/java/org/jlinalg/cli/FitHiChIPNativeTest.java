/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class FitHiChIPNativeTest {
    @TempDir Path dir;
    private static final String BED = "chr1\tstart1\tend1\tchr2\tstart2\tend2\tCC";
    private static String loop(String chrom, int a, int b, int count, String p, String q) {
        return String.join("\t", chrom, Integer.toString((a - 1) * 1000), Integer.toString(a * 1000),
                chrom, Integer.toString((b - 1) * 1000), Integer.toString(b * 1000),
                Integer.toString(count), p, q);
    }
    private int merge(Path source, String label) {
        return FitHiChIPMerge.run(new String[]{"--interactions", source.toString(), "--resolution", "1000",
                "--out", dir.resolve(label).toString()}, System.out, System.err);
    }
    private int score(Path source, String label, String... extra) {
        var args = new ArrayList<>(List.of("--interactions", source.toString(), "--out", dir.resolve(label).toString()));
        args.addAll(List.of(extra));
        return FitHiChIPExpected.run(args.toArray(String[]::new), System.out, System.err);
    }

    @Test void mergeUsesWholeRectangleForDensityAndFirstSignificantDuplicate() throws Exception {
        var lines = new ArrayList<String>();
        lines.add(BED + "\tP\tQ");
        for (int x = 1; x <= 7; x++) {
            for (int y = 11; y <= 17; y++) {
                if (x == 1 || x == 7 || y == 11 || y == 17)
                    lines.add(loop("chr1", x, y, 1, "0.0001", "0.001"));
            }
        }
        lines.add(loop("chr1", 4, 14, 5, "0.0001", "0.001"));
        lines.add(loop("chr1", 11, 1, 99, "0", "0.00001"));
        lines.add(loop("chr1", 70, 100, 3, "0.001", "0.01"));
        lines.add(loop("chr1", 90, 110, 9, "NA", "NA"));
        Path input = dir.resolve("ring.tsv");
        Files.write(input, lines);
        assertEquals(0, merge(input, "ring"));
        var result = Files.readAllLines(dir.resolve("ring/loops.tsv"));
        String[] best = result.get(1).split("\t");
        assertEquals("0", best[1]);
        assertEquals("10000", best[4]);
        assertEquals("1", best[6]);
        assertEquals("24", best[13]);
        assertEquals(25.0 / 49, Double.parseDouble(best[14]), 1e-14);
        String[] isolated = result.get(result.size() - 1).split("\t");
        assertEquals("5", isolated[13]);
        assertEquals(1.0, Double.parseDouble(isolated[14]));
        assertTrue(Files.readString(dir.resolve("ring/WARNINGS.md")).contains("duplicate rows: 1"));
    }

    @Test void headerlessBedpeAndAlreadyMergedInputCannotSilentlyLoseRows() throws Exception {
        Path input = dir.resolve("custom.tsv");
        String data = loop("chr1", 1, 4, 8, ".0001", ".001") + "\n"
                + loop("chr1", 6, 14, 3, ".0002", ".002") + "\n";
        Files.writeString(input, data);
        assertEquals(2, merge(input, "headerless"));
        assertFalse(Files.exists(dir.resolve("headerless/loops.tsv")));
        assertTrue(Files.readString(dir.resolve("headerless/WARNINGS.md")).contains("Add a header"));

        Files.writeString(input, "chromA\tleftA\trightA\tchromB\tleftB\trightB\tread_pairs\tp_nominal\tFDR\n" + data);
        assertEquals(0, merge(input, "custom"));
        Path merged = dir.resolve("custom/loops.tsv");
        assertEquals(3, Files.readAllLines(merged).size());
        assertEquals(2, merge(merged, "repeat"));
        assertFalse(Files.exists(dir.resolve("repeat/loops.tsv")));
        assertTrue(Files.readString(dir.resolve("repeat/WARNINGS.md")).contains("already merged"));
    }

    @Test void diagonalChainsUseEightNeighborsAndInclusiveSuppressionOfTwoBins() throws Exception {
        var lines = new ArrayList<>(List.of(BED + "\tP\tQ"));
        for (int i = 1; i <= 6; i++) lines.add(loop("chrX", i, i + 10, i, "0.001", "0.002"));
        Path file = dir.resolve("diagonal.tsv");
        Files.write(file, lines);
        assertEquals(0, merge(file, "diagonal"));
        var result = Files.readAllLines(dir.resolve("diagonal/loops.tsv"));
        assertEquals(3, result.size());
        assertEquals("6", result.get(1).split("\t")[6]);
        assertEquals("3", result.get(2).split("\t")[6]);
        assertEquals("21", result.get(2).split("\t")[13]);
    }

    @Test void strictFilteringCanReturnAnEmptyResultAndFailsOnInvalidSignificantP() throws Exception {
        Path input = dir.resolve("threshold.tsv");
        Files.writeString(input, BED + "\tP\tQ\n" + loop("chr1", 1, 4, 10, ".001", ".01") + "\n");
        assertEquals(0, merge(input, "empty"));
        assertEquals(1, Files.readAllLines(dir.resolve("empty/loops.tsv")).size());
        assertTrue(Files.readString(dir.resolve("empty/WARNINGS.md")).contains("No cis interactions"));
        Files.writeString(input, BED + "\tP\tQ\n" + loop("chr1", 1, 4, 10, "bad", ".001") + "\n");
        assertEquals(2, merge(input, "invalid"));
        assertFalse(Files.exists(dir.resolve("invalid/loops.tsv")));
    }

    @Test void inclusiveBinomialPlusBhMatchesHandCalculatedValues() throws Exception {
        Path input = dir.resolve("expected.tsv");
        Files.writeString(input, BED + "\texp_cc_Bias\nchr1\t0\t10\tchr1\t20\t30\t2\t1\n"
                + "chr1\t0\t10\tchr1\t30\t40\t4\t2\nchr1\t10\t20\tchr1\t30\t40\t5\t1\n");
        assertEquals(0, score(input, "scored"));
        List<String> result = Files.readAllLines(dir.resolve("scored/scored.tsv"));
        String[] a = result.get(1).split("\t"), b = result.get(2).split("\t"), c = result.get(3).split("\t");
        assertEquals(.2109375, Double.parseDouble(a[9]), 1e-15);
        assertEquals(.26171875, Double.parseDouble(a[10]), 1e-15);
        assertEquals(.26171875, Double.parseDouble(a[11]), 1e-15);
        assertEquals(.0625, Double.parseDouble(b[10]), 1e-15);
        assertEquals(.09375, Double.parseDouble(b[11]), 1e-15);
        assertEquals(0.0, Double.parseDouble(c[10]));
    }

    @Test void storedProbabilitiesUseDeclaredTrialTotalForHistoricalSubset() throws Exception {
        Path input = dir.resolve("stored.tsv");
        Files.writeString(input, BED + "\texp_cc_Bias\tp_Bias\nchr1\t0\t10\tchr1\t20\t30\t4\t1.9\t0.5\n");
        assertEquals(2, score(input, "missing-trials", "--stored-probability", "true"));
        assertEquals(0, score(input, "stored", "--stored-probability", "true", "--trials", "4"));
        var row = Files.readAllLines(dir.resolve("stored/scored.tsv")).get(1).split("\\t");
        assertEquals(.0625, Double.parseDouble(row[10]), 1e-15);
        assertTrue(Files.readString(dir.resolve("stored/WARNINGS.md")).contains("genome-wide"));
    }

    @Test void invalidModelProbabilitiesRetainMissingAndTrialsCanBeExplicit() throws Exception {
        Path input = dir.resolve("one.tsv");
        Files.writeString(input, BED + "\texp_cc_Bias\nchr1\t0\t10\tchr1\t20\t30\t2\t1.5\n");
        assertEquals(0, score(input, "truncated"));
        assertTrue(Files.readAllLines(dir.resolve("truncated/scored.tsv")).get(1).endsWith("\tNA\tNA\tNA"));
        assertTrue(Files.readString(dir.resolve("truncated/WARNINGS.md")).contains("undefined"));
        assertEquals(0, score(input, "override", "--trials", "2"));
        var row = Files.readAllLines(dir.resolve("override/scored.tsv")).get(1).split("\t");
        assertEquals(.5625, Double.parseDouble(row[10]), 1e-15);
    }
}
