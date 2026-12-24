/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieSbatTest {
    @TempDir Path dir;
    private Path prefix, bed, phenotype, loco, annotations, sets, masks;

    @BeforeEach void fixture() throws IOException {
        prefix = dir.resolve("four variants");
        var fam = new StringBuilder();
        var trait = new StringBuilder("FID IID Y\n");
        int[] y = {1, 3, 7, 9, 6, 4, 11, 14};
        for (int i = 0; i < y.length; i++) {
            fam.append("F s").append(i).append(" 0 0 1 -9\n");
            trait.append("F s").append(i).append(' ').append(y[i]).append('\n');
        }
        Files.writeString(Path.of(prefix + ".fam"), fam);
        phenotype = Files.writeString(dir.resolve("trait.tsv"), trait);
        loco = Files.writeString(dir.resolve("fit.loco"),
                "FID_IID F_s7 F_s6 F_s5 F_s4 F_s3 F_s2 F_s1 F_s0\n1 .4 -.3 .2 -.1 -.4 .3 -.2 .1\n");
        Files.writeString(Path.of(prefix + ".bim"),
                "1 a 0 101 A C\n1 b 0 102 T G\n1 c 0 103 C G\n1 d 0 104 G A\n");
        // First BIM allele dosages: a=10000000, b=21000001, c=11010010, d=12222222.
        bed = Files.write(Path.of(prefix + ".bed"), new byte[] {0x6c, 0x1b, 1,
                (byte) 0xfe, (byte) 0xff, (byte) 0xf8, (byte) 0xbf, (byte) 0xba, (byte) 0xef, 2, 0});
        sets = Files.writeString(dir.resolve("set.txt"), "G 1 77 c,b,a,d\n");
        annotations = Files.writeString(dir.resolve("anno.txt"), "a G lof\nb G mis\nc G mis\nd G high\n");
        masks = Files.writeString(dir.resolve("mask.txt"), "M lof,mis\nH high\n");
    }


    private static RegenieChiBar.Subsets rng() { return new RegenieChiBar.Subsets(17); }

    private static double[][] identity(int n) {
        var a = new double[n][n];
        for (int i = 0; i < n; i++) a[i][i] = 1;
        return a;
    }

    @Test void reproduceReferenceMersenneTwister64() {
        var gen = new RegenieChiBar.Subsets(5489);
        assertEquals("14514284786278117030", Long.toUnsignedString(gen.next()));
        assertEquals("4620546740167642908", Long.toUnsignedString(gen.next()));
    }

    @Test void orthogonalWeightsAreBinomialEvenWhenSampling() throws IOException {
        for (int n = 1; n <= 7; n++) for (int draws : List.of(1, 64)) {
            var w = RegenieChiBar.weights(identity(n), draws, rng());
            double mass = Math.scalb(1., -n);
            for (int i = 0; i <= n; i++) {
                assertEquals(mass, w[i], 1e-11);
                mass *= (double)(n-i)/(i+1);
            }
        }
    }

    @Test void fullSevenByFiveDesignHasBinomialWeightsAndPreservesTheStream() throws IOException {
        var basis = identity(36);
        var columns = new ArrayList<RegenieSbat.Column>();
        for (int i = 0; i < 35; i++) columns.add(column("x" + i, basis[i]));
        double[] y = new double[36];
        y[33] = 3;
        y[34] = -4;
        y[35] = 1;
        var gen = rng();
        var fit = RegenieSbat.fit(columns, y, 36, 1, gen);
        assertEquals(35, fit.retained().size());
        assertTrue(fit.sampled());
        assertEquals(9, fit.pos().statistic(), 1e-12);
        assertEquals(16, fit.neg().statistic(), 1e-12);
        // Build the independent signs distribution by convolution, without binomial counts.
        double[] expected = new double[36];
        expected[0] = 1;
        for (int n = 1; n <= 35; n++) {
            for (int i = n; i > 0; i--) expected[i] = (expected[i] + expected[i-1]) / 2;
            expected[0] /= 2;
        }
        assertArrayEquals(expected, fit.weights(), 1e-15);
        var ref = rng();
        for (int i = 0; i < 34 * 35 / 2; i++) ref.next();
        assertEquals(ref.next(), gen.next());
        columns.add(column("x35", basis[35]));
        assertThrows(IOException.class, () -> RegenieSbat.independent(columns));
    }

    @Test void correlatedLastPairUsesTheHighSubsetBitsAndFinalSobolCoordinate() throws IOException {
        double[][] gram = identity(35);
        gram[33][34] = gram[34][33] = .5;
        double[] w = RegenieChiBar.weights(gram, 1, rng());
        // 33 independent signs times a bivariate orthant at rho = +/-1/2.
        assertEquals(1./3, Math.scalb(w[0], 33), 5e-4);
        assertEquals(1./6, Math.scalb(w[35], 33), 5e-4);
        // Seed 17 selects neither, one, then both of indices 33 and 34 at k = 16, 17, 19.
        // The pair contributes 1/3, 1/4 and 1/6. Ratios cancel the common rescaling.
        assertEquals(2, w[16] / w[19], .005);
        assertEquals((17./19) * (4./3), w[16] / w[17], .002);
    }

    @Test void twoCorrelatedColumnsGiveAnalyticMassesAndIgnoreScale() throws IOException {
        double[][] gram = {{4,3},{3,9}};
        assertArrayEquals(new double[]{1./3, .5, 1./6}, RegenieChiBar.weights(gram, 10, rng()), 1e-12);
    }

    @Test void equicorrelationHalfIsProbabilityOneOfFiveNormalsIsLargest() throws IOException {
        double[][] gram = identity(4);
        for (int i = 0; i < 4; i++) for (int j = 0; j < i; j++) gram[i][j] = gram[j][i] = .5;
        var w = RegenieChiBar.weights(gram, 10, rng());
        assertEquals(.2, w[0], 1e-12);
        assertEquals(.5, w[1]+w[3], 1e-12);
    }

    @Test void rejectInvalidModelsInsteadOfAddingRidge() {
        for (double[][] gram : List.of(new double[][]{{1,1},{1,1}}, new double[][]{{1,0},{.1,1}},
                new double[][]{{1,.8,-.8},{.8,1,.8},{-.8,.8,1}}, identity(36)))
            assertThrows(IOException.class, () -> RegenieChiBar.weights(gram, 10, rng()));
    }

    private static RegenieSbat.Column column(String id, double... x) {
        return new RegenieSbat.Column(id, "M", new RegenieMasks.Bin("all", 1), .2, x, true);
    }

    @Test void useUnrestrictedResidualVarianceForBothDirections() throws IOException {
        var a = column("a", 1,0,0,0,0);
        var b = column("b", 0,1,0,0,0);
        var fit = RegenieSbat.fit(List.of(a,b,a), new double[]{3,-4,1,-1,0}, 4, 10, rng());
        assertEquals(List.of(a,b), fit.retained());
        assertEquals(1, fit.sigma2(), 1e-12);
        assertEquals(9, fit.pos().statistic(), 1e-12);
        assertEquals(16, fit.neg().statistic(), 1e-12);
        assertArrayEquals(new double[]{3,0}, fit.pos().beta(), 1e-12);
        assertArrayEquals(new double[]{0,-4}, fit.neg().beta(), 1e-12);
    }

    @Test void omitAtomAtZeroEvenForZeroStatistic() throws IOException {
        var fit = RegenieSbat.fit(List.of(column("a", 1,0,0)), new double[]{1,1,0}, 2, 10, rng());
        assertEquals(0, fit.neg().statistic());
        assertEquals(Math.log10(2), fit.neg().logP(), 1e-14);
    }

    @Test void exactHalfZeroIsSparse() {
        var g = new double[]{0,1,0,2};
        var x = RegenieSbat.sparseDosage(g);
        g[0] = .5;
        assertEquals(0, x[0]);
        assertNull(RegenieSbat.sparseDosage(g));
    }

    @Test void noResidualDfAndPerfectFitFail() {
        var input = List.of(column("a", 1,0,0));
        for (int df : List.of(1,2))
            assertThrows(IOException.class, () -> RegenieSbat.fit(input, new double[]{1,0,0}, df, 10, rng()));
    }

    private Path run(int expected, String name, String... options) throws IOException {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", "rgc-java", "--genotypes", prefix.toString(),
                "--phenotypes", phenotype.toString(), "--phenotype-columns", "Y", "--loco", loco.toString(),
                "--allele-order", "last", "--annotations", annotations.toString(), "--masks", masks.toString(),
                "--set-list", sets.toString(), "--min-mac", "1", "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = RegenieToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        for (String f : List.of("results.tsv","weights.tsv","components.tsv","sbat.tsv","variance/results.tsv",
                "burden/results.tsv")) assertEquals(expected == 0, Files.isRegularFile(out.resolve(f)), f);
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
        }
        return out;
    }

    @Test void insertedCutoffAndRepeatedBinsCountOnlyOnceForRank() throws IOException {
        Files.writeString(masks, "M1 lof\n");
        Path out = run(0, "one", "--aaf-bins", ".1,.2", "--vc-max-aaf", ".25");
        var rows = Files.readString(out.resolve("results.tsv"));
        assertTrue(rows.contains("ADD-BURDEN-ACAT_M1\tNA\tNA\t"));
        assertTrue(rows.contains("GENE_P_M1\tNA\tNA\t"));
        assertFalse(rows.contains("GENE_P\t"));
        assertTrue(rows.lines().anyMatch(x -> x.contains("ADD-BURDEN-ACAT_") && x.endsWith("DF=4")));
        assertTrue(rows.lines().anyMatch(x -> x.contains("ADD-BURDEN-SBAT_") && x.endsWith("DF=1")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("RANK REDUCTION"));
        assertEquals(3, Files.readAllLines(out.resolve("weights.tsv")).size());
    }

    @Test void implicitGroupsAndGeneAcatUseOnlyTheFourSummaries() throws IOException {
        Files.writeString(masks, "LoF lof\npLoF mis\nM1 lof,mis\n");
        Path out = run(0, "groups", "--aaf-bins", ".25", "--vc-max-aaf", ".25");
        var rows = Files.readAllLines(out.resolve("results.tsv"));
        for (String group : List.of("", "_M1", "_LoF", "_pLoF")) {
            var logs = new ArrayList<Double>();
            for (String name : List.of("ACATV-ACAT", "BURDEN-ACAT", "BURDEN-SBAT", "SKATO-ACAT")) {
                String s = rows.stream().filter(x -> x.contains("\tADD-" + name + group + "\t")).findFirst().orElseThrow();
                logs.add(Double.valueOf(s.split("\t")[11]));
            }
            String s = rows.stream().filter(x -> x.contains("\tGENE_P" + group + "\t")).findFirst().orElseThrow();
            assertEquals(RemetaAcat.combine(logs), Double.parseDouble(s.split("\t")[11]), 1e-12);
            assertEquals(group.isEmpty(), s.contains("STRONGEST_MASK="));
        }
    }

    @Test void reportMissingVarianceEvidenceAndSkippedSubgroup() throws IOException {
        Files.writeString(masks, "M1 high\nT mis\n");
        Path out = run(0, "partial", "--aaf-bins", ".25", "--vc-max-aaf", ".01");
        String status = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(status.contains("INCOMPLETE GENE TESTS"));
        assertTrue(Files.readString(out.resolve("components.tsv")).contains("NO_VALID_BURDEN"));
        assertTrue(Files.readString(out.resolve("results.tsv")).lines()
                .anyMatch(x -> x.contains("\tGENE_P\t") && x.contains("DF=2;")));
    }

    @Test void unsupportedOptionsAndMissingFilesHaveDistinctOutcomes() throws IOException {
        for (String option : List.of("vc-tests","test","mask-rule","seed","sbat-draws","gene-tests"))
            run(2, option, "--aaf-bins", ".25", "--vc-max-aaf", ".25", "--"+option, "-1");
        run(2, "cutoff", "--aaf-bins", ".25", "--vc-max-aaf", ".25,.50");
        Files.delete(masks);
        run(3, "missing", "--aaf-bins", ".25", "--vc-max-aaf", ".25");
    }
}
