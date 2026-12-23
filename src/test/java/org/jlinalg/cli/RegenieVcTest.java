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
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import jdistlib.Normal;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieVcTest {
    private static final String ALL = "skat,skato,skato-acat,acatv,acato-full";
    private static final String ID = "G.M.0.25";
    @TempDir Path dir;
    private Path prefix, bed, phenotype, loco, annotations, sets, masks;
    private String order = "last";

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

    private Path run(int expected, String name, String method, int mac, String... options) throws IOException {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", method, "--genotypes", prefix.toString(),
                "--phenotypes", phenotype.toString(), "--phenotype-columns", "Y", "--loco", loco.toString(),
                "--allele-order", order, "--annotations", annotations.toString(), "--masks", masks.toString(),
                "--set-list", sets.toString(), "--min-mac", Integer.toString(mac), "--out", out.toString()));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = RegenieToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        if (method.equals("vc-java")) {
            for (String file : List.of("results.tsv", "membership.tsv", "columns.tsv", "rho.tsv", "excluded.tsv"))
                assertEquals(expected == 0, Files.isRegularFile(out.resolve(file)), file);
        }
        if (expected != 0) {
            String marker = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(UTF_8).contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
        }
        return out;
    }

    private Path vc(int code, String name, int mac, String cutoff, int threshold, String tests) throws IOException {
        return run(code, name, "vc-java", mac, "--vc-max-aaf", cutoff, "--vc-mac-thr",
                Integer.toString(threshold), "--vc-tests", tests);
    }

    private static Map<String,Map<String,String>> results(Path out, String id) throws IOException {
        var rows = new LinkedHashMap<String,Map<String,String>>();
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "CHROM", "GENPOS", "ID",
                "ALLELE0", "ALLELE1", "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P")) {
            for (var row : table) {
                assertTrue(row.isConsistent());
                assertEquals(id, row.get("ID"));
                assertEquals("1", row.get("CHROM"));
                assertEquals("77", row.get("GENPOS"));
                assertEquals("ref", row.get("ALLELE0"));
                assertEquals(id.substring(2), row.get("ALLELE1"));
                assertEquals("8", row.get("N"));
                for (String field : List.of("A1FREQ", "BETA", "SE")) assertEquals("NA", row.get(field));
                assertNull(rows.put(row.get("TEST"), row.toMap()));
            }
        }
        assertFalse(rows.isEmpty());
        return rows;
    }

    private double burden(String cutoff) throws IOException {
        Path out = run(0, "burden", "burden-java", 1, "--aaf-bins", cutoff, "--mask-rule", "max");
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "ID", "CHISQ")) {
            for (var row : table)
                if (row.get("ID").equals("G.M." + cutoff)) return Double.parseDouble(row.get("CHISQ"));
        }
        throw new AssertionError("No numerical burden bin");
    }

    @Test void allTestsReduceToMaxBurdenAfterUltraRareCollapse() throws IOException {
        // No site alone reaches MAC 5. The combined max dosage 21010011 has MAC 6.
        var rows = results(vc(0, "collapsed", 5, "0.25", 10, ALL), ID);
        assertEquals(Set.of("ADD-SKAT", "ADD-SKATO", "ADD-SKATO-ACAT", "ADD-ACATV", "ADD-ACATO"), rows.keySet());
        double chi = burden("0.25");
        assertEquals(0.013179518656497987, chi, 1e-10);
        for (var row : rows.values()) {
            assertEquals(chi, Double.parseDouble(row.get("CHISQ")), 1e-9);
            assertEquals(-Math.log10(twoSided(chi)), Double.parseDouble(row.get("LOG10P")), 1e-9);
        }
    }

    private static double twoSided(double chi) {
        return 2 * Normal.cumulative(-Math.sqrt(chi), 0, 1, true, false);
    }

    private void pair() throws IOException {
        Files.writeString(annotations, "a G pair\nb G pair\nc G other\nd G other\n");
        Files.writeString(masks, "M pair\n");
    }

    @Test void twoOrthogonalSitesGiveClosedFormSkatTailUntilThresholdReached() throws IOException {
        pair();
        byte[] bytes = Files.readAllBytes(bed);
        // 11110000 and 11001100 have equal AAF, zero centered cross product and norm squared 2.
        bytes[3] = (byte) 0xaa;
        bytes[4] = (byte) 0xff;
        bytes[5] = bytes[6] = (byte) 0xfa;
        Files.write(bed, bytes);
        var split = results(vc(0, "split", 1, "0.25", 3, "skat"), ID);
        assertEquals(Set.of("ADD-SKAT"), split.keySet());
        // Center the phenotype, divide by sqrt(130.875/7), subtract LOCO, then rescale to norm sqrt(7).
        // The two standardized squared scores sum to a chi-square with two degrees of freedom.
        double chi2 = 1.118475518063554 + 4.630035554767829;
        assertEquals(chi2 / (2 * Math.log(10)), Double.parseDouble(split.get("ADD-SKAT").get("LOG10P")), 2e-5);
        var merged = results(vc(0, "merged", 1, "0.25", 4, "skat"), ID);
        assertEquals(burden("0.25"), Double.parseDouble(merged.get("ADD-SKAT").get("CHISQ")), 1e-9);
    }

    @Test void acatvCombinesDifferentFrequencyWeightsWithoutCollapse() throws IOException {
        pair();
        var rows = results(vc(0, "individual", 1, "0.25", 0, "acatv"), ID);
        assertEquals(Set.of("ADD-ACATV"), rows.keySet());
        // Independent one-site chi-squares from the centered dosage and scaled residual dot products.
        double pa = twoSided(2.310141635888941), pb = twoSided(1.3292355497861852);
        // Squared Beta(1,25) weights times p(1-p). The common constant cancels.
        double wa = Math.pow(15.0 / 16, 49) / 16, wb = Math.pow(.75, 49) / 4;
        double cauchy = (wa * Math.tan(Math.PI * (.5 - pa)) + wb * Math.tan(Math.PI * (.5 - pb))) / (wa + wb);
        double expected = .5 - Math.atan(cauchy) / Math.PI;
        assertEquals(-Math.log10(expected), Double.parseDouble(rows.get("ADD-ACATV").get("LOG10P")), 1e-9);
    }

    @Test void reverseOrientationChangesWhichSetQualifiesBeforeMinorAlleleWeighting() throws IOException {
        order = "first";
        var rows = results(vc(0, "reverse", 1, "0.25", 0, "skat,acatv"), "G.H.0.25");
        assertEquals(Set.of("ADD-SKAT", "ADD-ACATV"), rows.keySet());
        for (var row : rows.values()) assertEquals(2.310141635888941, Double.parseDouble(row.get("CHISQ")), 1e-9);
    }

    @Test void imputedCollapsedColumnUsesFullSampleSize() throws IOException {
        byte[] bytes = Files.readAllBytes(bed);
        bytes[5] = (byte) 0xf4; // b missing for s1, c still observed
        bytes[6] = (byte) 0xbd; // b and c both missing for s4
        bytes[8] = (byte) 0xed;
        Files.write(bed, bytes);
        Files.writeString(masks, "M mis\n");
        var rows = results(vc(0, "missing-calls", 1, "0.5", 10, "skat,acatv"), "G.M.0.5");
        double chi = burden("0.5");
        for (var row : rows.values()) assertEquals(chi, Double.parseDouble(row.get("CHISQ")), 1e-9);
    }

    @Test void invalidThresholdsAndMethodsPublishNoScoreTables() throws IOException {
        vc(2, "threshold", 1, "0.25", -1, "skat");
        vc(2, "cutoff", 1, "1.1", 10, "skat");
        vc(2, "invalid", 1, "0.25", 10, "not-a-test");
        vc(2, "empty", 7, "0.25", 10, "skat");
    }

    @Test void missingAndAmbiguousInputsAreDistinctFailures() throws IOException {
        Files.writeString(annotations, Files.readString(annotations) + "a G mis\n");
        vc(2, "ambiguous", 1, "0.25", 10, "skat");
        annotations = dir.resolve("unavailable");
        vc(3, "missing", 1, "0.25", 10, "skat");
    }

    @Test void combineWithinSourceTestAndReportMissingMasks() throws IOException {
        var out = run(0, "aggregate", "vc-java", 1, "--vc-max-aaf", "0.25", "--vc-mac-thr", "10",
                "--vc-tests", ALL, "--combine-masks", "acat");
        var values = results(out, ID);
        var seen = new java.util.HashSet<String>();
        try (var table = AnalysisFileSupport.open(out.resolve("gene-acat.tsv"), "SET", "SOURCE_TEST",
                "MASK_COUNT", "DEFINED_MASKS", "MASKS", "LOG10P")) {
            for (var row : table) {
                assertEquals("G", row.get("SET"));
                assertTrue(seen.add(row.get("SOURCE_TEST")));
                assertEquals("1", row.get("MASK_COUNT"));
                assertEquals("2", row.get("DEFINED_MASKS"));
                assertEquals("M", row.get("MASKS"));
                assertEquals(values.get(row.get("SOURCE_TEST")).get("LOG10P"), row.get("LOG10P"));
            }
        }
        assertEquals(values.keySet(), seen);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("CROSS-MASK ACAT"));
        run(2, "unsupported", "vc-java", 1, "--vc-max-aaf", "0.25", "--vc-tests", ALL,
                "--combine-masks", "unrecognized");
    }

    @Test void keepLogScaleWhenTheTwoDegreeTailUnderflows() throws IOException {
        double score = Math.sqrt(1000);
        var fit = RegenieVcStats.test(Set.of("skat"), new double[][]{{1, 0}, {0, 1}},
                new double[]{score, score}, new double[]{1, 1}, new double[]{1, 1});
        var value = fit.tests().get("SKAT");
        // Chi-square with 2 df has exact survival exp(-Q/2).
        assertEquals(1000/Math.log(10), value.logP(), 1e-9);
        double scale = 2000 + Math.log(2/Math.PI);
        assertEquals(scale - Math.log(scale), value.chisq(), 1e-8);
        assertEquals("LIU_LOG", value.method());
    }

    @Test void retainIndependentAcatVWhenTheConditionalKernelIsEmpty() throws IOException {
        var fit = RegenieVcStats.test(Set.of("skato", "acatv"), new double[][]{{1, 1}, {1, 1}},
                new double[]{2, 2}, new double[]{1, 1}, new double[]{1, 1});
        assertEquals(Set.of("ACATV"), fit.tests().keySet());
        assertEquals(4, fit.tests().get("ACATV").chisq(), 1e-9);
        assertEquals("EMPTY_CONDITIONAL_SPECTRUM", fit.issue());
    }
}
