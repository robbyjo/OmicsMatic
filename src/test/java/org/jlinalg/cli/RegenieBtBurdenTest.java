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
import java.util.Map;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieBtBurdenTest {
    @TempDir Path dir;
    private Path prefix, phenotype, covariates, loco;
    private static final String HEADER = "FID_IID A_i_8 A_i_7 A_i_6 A_i_5 A_i_4 A_i_3 A_i_2 A_i_1\n";
    private static final String CHR1 = "1 0 0 0 0 0 0 0 0\n";
    private static final String CHR2 = "2 0 0 0 0 0 0 0 0\n";
    private static final int[] Y = {1, 1, 1, 0, 0, 1, 0, 0};

    @BeforeEach void prepare() throws IOException {
        prefix = dir.resolve("two chromosomes");
        var fam = new StringBuilder();
        for (int i = 1; i <= 8; i++) fam.append("A i_").append(i).append(" 0 0 1 -9\n");
        Files.writeString(Path.of(prefix + ".fam"), fam);
        Files.writeString(Path.of(prefix + ".bim"), "1 rs1 0 101 A C\n2 rs2 0 202 G T\n");
        // FAM-order A1 counts: rs1 = 2 2 1 0 1 0 2 1, rs2 = 0 0 1 1 2 2 1 0.
        writeBed(0xe0, 0x8e);
        phenotype = dir.resolve("trait.tsv");
        writeTrait(Y);
        Files.writeString(dir.resolve("sets.txt"), "G 1 100 rs1\nH 2 200 rs2\n");
        Files.writeString(dir.resolve("classes.txt"), "M lof\n");
        Files.writeString(dir.resolve("anno.txt"), "rs1 G lof\nrs2 H lof\n");
        var table = new StringBuilder("FID\tIID\tX\n");
        for (int i : new int[]{8, 1, 3, 5, 4, 6, 7, 2})
            table.append("A\ti_").append(i).append('\t').append(i <= 4 ? 0 : 1).append('\n');
        covariates = Files.writeString(dir.resolve("adjust.tsv"), table);
        loco = Files.writeString(dir.resolve("predictions.loco"), HEADER + CHR2 + CHR1);
    }

    private void writeBed(int low, int high) throws IOException {
        Files.write(Path.of(prefix + ".bed"), new byte[] {
                0x6c, 0x1b, 1, (byte) low, (byte) high, (byte) 0xaf, (byte) 0xe0});
    }

    private void writeTrait(int... values) throws IOException {
        var table = new StringBuilder("FID\tIID\tY\n");
        for (int i : new int[]{3, 5, 2, 8, 7, 1, 6, 4})
            table.append("A\ti_").append(i).append('\t').append(values[i-1]).append('\n');
        Files.writeString(phenotype, table);
    }

    private Path run(int expected, String name, String... options) {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", "bt-burden-java", "--genotypes", prefix.toString(),
                "--phenotype-columns", "Y", "--out", out.toString()));
        var extra = List.of(options);
        if (!extra.contains("--model")) args.addAll(List.of("--phenotypes", phenotype.toString(), "--loco", loco.toString()));
        if (!extra.contains("--allele-order")) args.addAll(List.of("--allele-order", "last"));
        if (!extra.contains("--min-mac")) args.addAll(List.of("--min-mac", "1"));
        args.addAll(List.of("--annotations", dir.resolve("anno.txt").toString(),
                "--set-list", dir.resolve("sets.txt").toString(), "--masks", dir.resolve("classes.txt").toString(),
                "--aaf-bins", "all"));
        if (!extra.contains("--mask-rule")) args.addAll(List.of("--mask-rule", "max"));
        args.addAll(extra);
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = RegenieToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        assertEquals(expected == 0, Files.isRegularFile(out.resolve("results.tsv")), bytes.toString(UTF_8));
        return out;
    }

    private static List<Map<String,String>> results(Path out) throws IOException {
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "CHROM", "GENPOS", "ID",
                "ALLELE0", "ALLELE1", "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P",
                "SCORE_LOG10P", "CORRECTION")) {
            var rows = new ArrayList<Map<String,String>>();
            for (var row : table) {
                assertTrue(row.isConsistent());
                rows.add(row.toMap());
            }
            return rows;
        }
    }

    @Test void observeAllelesBeforeCodingAndKeepBothLocoRows() throws IOException {
        var out = run(0, "basic", "--adjust", "bh");
        var rows = results(out);
        assertEquals(2, rows.size());
        var a = rows.get(0);
        assertEquals("G.M.all", a.get("ID"));
        assertEquals("0.5625", a.get("A1FREQ"));
        assertEquals("0.625", a.get("A1FREQ_CASES"));
        assertEquals("0.5", a.get("A1FREQ_CONTROLS"));
        assertEquals("4", a.get("N_CASES"));
        assertEquals("4", a.get("N_CONTROLS"));
        assertEquals("SCORE", a.get("CORRECTION"));
        assertEquals("H.M.all", rows.get(1).get("ID"));
        assertTrue(Files.readString(out.resolve("bh.tsv")).contains("\t2\t0\t"));
        Files.writeString(loco, HEADER + CHR1);
        var failed = run(2, "wrong-chromosome");
        assertFalse(Files.exists(failed.resolve("membership.tsv")));
    }

    @Test void changingOneOffsetVectorAffectsOnlyThatChromosome() throws IOException {
        var a = results(run(0, "reference"));
        Files.writeString(loco, HEADER + CHR1 + "2 1 1 1 1 -1 -1 -1 -1\n");
        var b = results(run(0, "offset"));
        assertEquals(a.get(0), b.get(0));
        assertNotEquals(a.get(1).get("BETA"), b.get(1).get("BETA"));
    }

    @Test void explicitOneTwoCodingAndIneligibleTraitFlags() throws IOException {
        var original = results(run(0, "before"));
        writeTrait(2,2,2,1,1,2,1,1);
        assertEquals(original, results(run(0, "after", "--binary-coding", "1/2")));
        run(2, "nocoding");
        run(2, "rint", "--rint", "false");
    }

    @Test void strictSiteMafUsesMinorFrequencyAndRejectsEquality() throws IOException {
        // rs1 has MAF 7/16 and AAF 9/16, while rs2 has MAF 7/16.
        run(2, "at-limit", "--site-maf-lt", ".4375");
        assertEquals(2, results(run(0, "above", "--site-maf-lt", ".438")).size());
        writeBed(0xfe,0xff);
        var out = run(0, "low", "--site-maf-lt", ".2");
        assertTrue(Files.readString(out.resolve("sites.tsv")).contains("SITE_MAF"));
        assertTrue(results(out).stream().noneMatch(r -> "2".equals(r.get("CHROM"))));
    }

    @Test void recessiveCountsAndFrequencyUseDifferentDosages() throws IOException {
        var out = run(0, "rec", "--test", "recessive", "--min-homs", "3");
        var rows = results(out);
        assertEquals(1, rows.size());
        assertEquals("REC", rows.get(0).get("TEST"));
        assertEquals("0.625", rows.get(0).get("A1FREQ_CASES"));
        assertTrue(Files.readString(out.resolve("excluded.tsv")).contains("LOW_HOM_COUNT"));
    }

    @Test void observedCountsOmitMissingCallsBeforeImputation() throws IOException {
        writeBed(0xe1, 0x8e);
        var row = results(run(0, "missing")).get(0);
        assertEquals("7", row.get("N"));
        assertEquals("3", row.get("N_CASES"));
        assertEquals("4", row.get("N_CONTROLS"));
        assertEquals("0.5", row.get("A1FREQ_CASES"));
    }

    @Test void underflowAndTiesStayOnLogScale() {
        var entries = new ArrayList<RegenieBtBurden.Entry>();
        entries.add(new RegenieBtBurden.Entry("a", 1));
        entries.add(new RegenieBtBurden.Entry("b", 500));
        entries.add(new RegenieBtBurden.Entry("c", 1));
        entries.add(new RegenieBtBurden.Entry("d", 0));
        assertArrayEquals(new double[]{500-Math.log10(4), 1-Math.log10(4./3), 1-Math.log10(4./3), 0},
                RegenieBtBurden.bh(entries), 1e-12);
    }

    @Test void degenerateScoreWithholdsFamilyAdjustment() throws IOException {
        writeBed(0xaa, 0xaa);
        var out = run(0, "one", "--adjust", "bh");
        assertEquals(1, results(out).size());
        String text = Files.readString(out.resolve("bh.tsv"));
        assertTrue(text.contains("\t2\t1\t"));
        assertTrue(text.contains("\tNA\tINCOMPLETE"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("BH WITHHELD"));
    }

    @Test void fullySeparatedCaseBurdenHasClosedFormFirthSolutions() throws IOException {
        writeBed(0xc0, 0xf3);
        for (String correction : List.of("firth", "firth-approx")) {
            var row = results(run(0, correction, "--correction", correction, "--p-threshold", ".05",
                    "--firth-se", "true")).get(0);
            double beta = correction.equals("firth") ? Math.log(9) : Math.log(17);
            assertEquals(beta, Double.parseDouble(row.get("BETA")), 1e-6);
            assertEquals(beta/Math.sqrt(Double.parseDouble(row.get("CHISQ"))),
                    Double.parseDouble(row.get("SE")), 1e-6);
        }
    }

    @Test void sparseFirthUsesOnlyCarriersWhenSelected() throws IOException {
        writeBed(0xc0, 0xf3);
        var row = results(run(0, "sparse", "--correction", "firth-approx", "--p-threshold", ".05",
                "--approx-carriers", "true")).get(0);
        assertEquals(Math.log(9), Double.parseDouble(row.get("BETA")), 1e-6);
        assertEquals(1/Math.sqrt(.36), Double.parseDouble(row.get("SE")), 1e-6);
    }

    @Test void unitLeverageSingletonConvergesToPenalizedTwoGroupOdds() throws IOException {
        writeBed(0xfe, 0xff);
        var row = results(run(0, "singleton", "--correction", "firth", "--p-threshold", ".99")).get(0);
        // One exposed case and no exposed controls. Three other cases, four other controls.
        assertEquals("FIRTH", row.get("CORRECTION"));
        assertEquals(Math.log((1.5/.5)/(3.5/4.5)), Double.parseDouble(row.get("BETA")), 1e-6);
    }

    @Test void refuseBadThresholdsAndUnsupportedMethods() {
        run(2, "homs", "--min-homs", "3");
        run(2, "bad-adjust", "--adjust", "bonferroni");
        run(2, "bad-correct", "--correction", "spa");
        run(2, "bad-test", "--mask-rule", "sum", "--test", "recessive");
        run(2, "bad-threshold", "--correction", "firth", "--p-threshold", "1");
        run(2, "maf", "--site-maf-lt", ".501");
        run(2, "negative", "--site-maf-lt", "-.1");
        run(2, "none", "--min-mac", "50");
    }

    @Test void missingMaskIsActionableSkip() throws IOException {
        Files.delete(dir.resolve("classes.txt"));
        Path out = run(3, "skip");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("sites.tsv")));
    }
}
