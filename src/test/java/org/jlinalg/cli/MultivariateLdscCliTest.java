/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MultivariateLdscCliTest {
    private static final String TRAITS = "trait\tfile\tsample_prevalence\tpopulation_prevalence\n"
            + "A\ta.tsv\tNA\tNA\nB\tb.tsv\tNA\tNA\nC\tc.tsv.gz\tNA\tNA\n";
    private static final String HEADER = "SNP\tA1\tA2\tZ\tN\n";
    private static final String LD_HEADER = "CHR\tSNP\tBP\tL2\n";
    private static final List<String> LABELS = List.of("A", "B", "C");
    private static final List<String> PAIRS = List.of("A:A", "A:B", "A:C", "B:B", "B:C", "C:C");
    private static final double EPS = 1e-11;

    @TempDir Path dir;
    private int attempts;

    private static void gzip(Path file, String contents) throws IOException {
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            out.write(contents.getBytes(StandardCharsets.UTF_8));
        }
    }

    @BeforeEach void panel() throws IOException {
        Files.writeString(dir.resolve("traits.tsv"), TRAITS);
        Files.createDirectory(dir.resolve("ld"));
        Files.createDirectory(dir.resolve("wld"));
        Files.writeString(dir.resolve("ld/1.l2.M_5_50"), "1000\n");
        StringBuilder ld = new StringBuilder(LD_HEADER), weights = new StringBuilder(LD_HEADER);
        StringBuilder a = new StringBuilder(HEADER), b = new StringBuilder(HEADER), c = new StringBuilder(HEADER);
        // The five blocks have 8, 8, 8, 8 and 9 rows. Each has four high-LD markers.
        // Mean chi-square stays below one, so the fitted weights depend only on wLD.
        for (int i = 0; i < 41; ++i) {
            int block = Math.min(i / 8, 4);
            boolean high = i % 2 == 1;
            String id = "rs" + (i + 1);
            String prefix = "1\t" + id + "\t" + (101 + i) + "\t";
            ld.append(prefix).append(high ? 2 : 1).append('\n');
            weights.append(prefix).append(block == 4 ? 4 : 2).append('\n');
            double za = high ? .3 + .1 * block : .1;
            double zb = high ? (.2 + .1 * block) * (i % 8 == 7 ? -1 : 1) : .1;
            double zc = high ? (i % 4 == 1 ? .5 : -.5) : .1;
            a.append(id).append("\tA\tG\t").append(za).append("\t1000\n");
            // B is deliberately reversed for every high-LD marker.
            b.append(id).append(high ? "\tG\tA\t" : "\tA\tG\t").append(high ? -zb : zb).append("\t4000\n");
            c.append(id).append("\tA\tG\t").append(zc).append("\t1000\n");
        }
        gzip(dir.resolve("ld/1.l2.ldscore.gz"), ld.toString());
        gzip(dir.resolve("wld/1.l2.ldscore.gz"), weights.toString());
        Files.writeString(dir.resolve("a.tsv"), a);
        Files.writeString(dir.resolve("b.tsv"), b);
        gzip(dir.resolve("c.tsv.gz"), c.toString());
    }

    private Path run(int code, int blocks, boolean stand, boolean separate) throws IOException {
        Path dest = dir.resolve("fit" + ++attempts);
        var args = new ArrayList<>(List.of("ldsc", "--traits", dir.resolve("traits.tsv").toString(),
                "--ld", dir.resolve("ld").toString(), "--chr", "1", "--blocks", Integer.toString(blocks),
                "--stand", Boolean.toString(stand), "--out", dest.toString()));
        if (separate) args.addAll(List.of("--wld", dir.resolve("wld").toString()));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code, GenomicsemToolsCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        if (code != 0) {
            String tag = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(tag), log::toString);
            for (String name : List.of("S", "I", "V", "S_Stand", "V_Stand"))
                assertFalse(Files.exists(dest.resolve(name + ".tsv")), name);
        }
        return dest;
    }

    private static double[][] matrix(Path dest, String name, List<String> labels) throws IOException {
        List<String> lines = Files.readAllLines(dest.resolve(name + ".tsv"));
        int n = labels.size();
        assertEquals(n + 1, lines.size());
        assertEquals("id\t" + String.join("\t", labels), lines.get(0));
        double[][] x = new double[n][n];
        for (int i = 0; i < n; ++i) {
            String[] row = lines.get(i + 1).split("\t", -1);
            assertEquals(n + 1, row.length);
            assertEquals(labels.get(i), row[0]);
            for (int j = 0; j < n; ++j) {
                x[i][j] = Double.parseDouble(row[j + 1]);
                assertTrue(Double.isFinite(x[i][j]));
                if (j < i) assertEquals(x[j][i], x[i][j], EPS);
            }
        }
        return x;
    }

    @Test void computesJointSamplingCovarianceUsingTheSameBlockIndexAcrossPairs() throws IOException {
        var dest = run(0, 5, true, false);
        double[][] s = matrix(dest, "S", LABELS), intercept = matrix(dest, "I", LABELS);
        double[][] v = matrix(dest, "V", PAIRS);
        // With just two L2 values, the slope is the difference in group means.
        // The M / Nbar multipliers are 1 for AA, 1/2 for AB, and 1/4 for BB.
        assertArrayEquals(new double[]{.26, .05, -.01}, s[0], EPS);
        assertArrayEquals(new double[]{.05, .0425, .045}, s[1], EPS);
        assertEquals(.24, s[2][2], EPS);
        assertArrayEquals(new double[]{-.25, -.09, .02}, intercept[0], EPS);
        // The scaled AA and AB pseudovalues are (.08,.15,.24,.35,.48)
        // and (.01,.025,.045,.07,.1). V uses their sample covariance divided by five.
        assertEquals(.00507, v[0][0], EPS);
        assertEquals(.0011425, v[0][1], EPS);
        assertEquals(0, v[0][2], EPS);
        double[][] corr = matrix(dest, "S_Stand", LABELS), vs = matrix(dest, "V_Stand", PAIRS);
        double denom = Math.sqrt(.26 * .0425);
        assertEquals(1, corr[0][0], EPS);
        assertEquals(.05 / denom, corr[0][1], EPS);
        assertEquals(.0011425 / (.26 * denom), vs[0][1], EPS);
    }

    @Test void separateWeightsChangeTheContributionOfTheLastBlock() throws IOException {
        var dest = run(0, 5, false, true);
        double expected = (.09 + .16 + .25 + .36 + .49 / 2) / 4.5 - .01;
        assertEquals(expected, matrix(dest, "S", LABELS)[0][0], EPS);
        assertFalse(Files.exists(dest.resolve("S_Stand.tsv")));
        assertFalse(Files.exists(dest.resolve("V_Stand.tsv")));
    }

    @Test void liabilityRescalesBothAxesOfSamplingCovariance() throws IOException {
        Files.writeString(dir.resolve("traits.tsv"), TRAITS.replace("a.tsv\tNA\tNA", "a.tsv\t0.5\t0.5"));
        var dest = run(0, 5, true, false);
        double scale = Math.PI / 2;
        double[][] s = matrix(dest, "S", LABELS);
        assertEquals(.26 * scale, s[0][0], EPS);
        assertEquals(.05 * Math.sqrt(scale), s[0][1], EPS);
        assertEquals(.0011425 * scale * Math.sqrt(scale), matrix(dest, "V", PAIRS)[0][1], EPS);
        assertEquals(.05 / Math.sqrt(.26 * .0425), matrix(dest, "S_Stand", LABELS)[0][1], EPS);
    }

    @Test void missingInputSkipsTheRun() throws IOException {
        Files.writeString(dir.resolve("traits.tsv"), TRAITS.replace("b.tsv", "absent.tsv"));
        run(3, 5, true, false);
    }

    @Test void incompatibleAndInvalidAllelesFail() throws IOException {
        Path b = dir.resolve("b.tsv");
        String original = Files.readString(b);
        Files.writeString(b, original.replace("rs1\tA\tG", "rs1\tA\tC"));
        run(2, 5, true, false);
        Files.writeString(b, original.replace("rs1\tA\tG", "rs1\tG\tG"));
        run(2, 5, true, false);
    }

    @Test void duplicateVariantOrTraitFails() throws IOException {
        Path a = dir.resolve("a.tsv");
        String original = Files.readString(a);
        Files.writeString(a, original.replace("rs2\t", "rs1\t"));
        run(2, 5, true, false);
        Files.writeString(a, original);
        Files.writeString(dir.resolve("traits.tsv"), TRAITS.replace("B\tb.tsv", "A\tb.tsv"));
        run(2, 5, true, false);
    }

    @Test void singularLdDesignAndEmptyBlocksFail() throws IOException {
        run(2, 41, false, false);
        run(2, 42, false, false);
        StringBuilder ld = new StringBuilder(LD_HEADER);
        for (int i = 1; i <= 41; ++i)
            ld.append("1\trs").append(i).append('\t').append(100 + i).append("\t2\n");
        gzip(dir.resolve("ld/1.l2.ldscore.gz"), ld.toString());
        run(2, 5, false, false);
    }

    @Test void negativeHeritabilityIsRetainedOnlyWithoutStandardization() throws IOException {
        StringBuilder a = new StringBuilder(HEADER);
        for (int i = 1; i <= 41; ++i)
            a.append("rs").append(i).append("\tA\tG\t").append(i % 2 == 1 ? .5 : .1).append("\t1000\n");
        Files.writeString(dir.resolve("a.tsv"), a);
        run(2, 5, true, false);
        var dest = run(0, 5, false, false);
        assertEquals(-.24, matrix(dest, "S", LABELS)[0][0], EPS);
        assertFalse(Files.exists(dest.resolve("S_Stand.tsv")));
        assertFalse(Files.exists(dest.resolve("V_Stand.tsv")));
    }
}
