/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import static java.nio.charset.StandardCharsets.UTF_8;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RegenieQtTest {
    @TempDir Path dir;
    private Path prefix, phenotype, covariate, loco;
    private static final String HEADER = "FID_IID A_i_8 A_i_7 A_i_6 A_i_5 A_i_4 A_i_3 A_i_2 A_i_1\n";
    private static final String CHR2 = "2 .25 .5 -.5 -.25 -.25 -.5 .5 .25\n";
    private static final String CHR1 = "1 .4 -.3 .2 -.1 -.4 .3 -.2 .1\n";
    private static final int[] Y = {1, 3, 7, 9, 6, 4, 11, 14};

    @BeforeEach void prepare() throws IOException {
        prefix = dir.resolve("two chromosomes");
        var fam = new StringBuilder();
        for (int i = 1; i <= 8; i++) fam.append("A i_").append(i).append(" 0 0 1 -9\n");
        Files.writeString(Path.of(prefix + ".fam"), fam);
        Files.writeString(Path.of(prefix + ".bim"), "1 rs1 0 101 A C\n2 rs2 0 202 G T\n");
        // Variant-major PLINK bytes, low bits first. BIM A1 counts in FAM order:
        // rs1 = 2 2 1 0 1 0 2 1  and  rs2 = 0 0 1 1 2 2 1 0.
        Files.write(Path.of(prefix + ".bed"), new byte[] {
                0x6c, 0x1b, 1, (byte) 0xe0, (byte) 0x8e, (byte) 0xaf, (byte) 0xe0});
        phenotype = dir.resolve("trait.tsv");
        writeTrait(Y);
        var x = new StringBuilder("FID\tIID\tX\n");
        for (int i : new int[]{8, 1, 3, 5, 4, 6, 7, 2})
            x.append("A\ti_").append(i).append('\t').append(i <= 4 ? 0 : 1).append('\n');
        covariate = Files.writeString(dir.resolve("adjust.tsv"), x);
        loco = Files.writeString(dir.resolve("predictions.loco"), HEADER + CHR2 + CHR1);
    }

    private void writeTrait(int[] values) throws IOException {
        var table = new StringBuilder("FID\tIID\tY\n");
        for (int i : new int[]{3, 5, 2, 8, 7, 1, 6, 4})
            table.append("A\ti_").append(i).append('\t').append(values[i-1]).append('\n');
        Files.writeString(phenotype, table);
    }

    private Path run(int expected, String name, String order, String... extra) {
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--method", "qt-java", "--genotypes", prefix.toString(),
                "--phenotypes", phenotype.toString(), "--phenotype-columns", "Y", "--loco", loco.toString(),
                "--allele-order", order, "--min-mac", "1", "--out", out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes, true, UTF_8)) {
            int code = RegenieToolsCli.run(args.toArray(String[]::new), stream, stream);
            assertEquals(expected, code, bytes.toString(UTF_8));
        }
        assertEquals(expected == 0, Files.isRegularFile(out.resolve("results.tsv")), bytes.toString(UTF_8));
        return out;
    }

    private static Map<String,Map<String,String>> results(Path dir) throws IOException {
        var records = new LinkedHashMap<String,Map<String,String>>();
        try (var table = AnalysisFileSupport.open(dir.resolve("results.tsv"), "CHROM", "GENPOS", "ID",
                "ALLELE0", "ALLELE1", "A1FREQ", "N", "TEST", "BETA", "SE", "CHISQ", "LOG10P")) {
            for (var row : table) {
                assertTrue(row.isConsistent());
                assertNull(records.put(row.get("ID"), row.toMap()));
            }
        }
        assertEquals(2, records.size());
        for (int i = 1; i <= 2; i++) {
            var row = records.get("rs" + i);
            assertNotNull(row);
            assertEquals(Integer.toString(i), row.get("CHROM"));
            assertEquals(Integer.toString(101*i), row.get("GENPOS"));
            assertEquals("8", row.get("N"));
            assertEquals("ADD", row.get("TEST"));
        }
        return records;
    }

    private static void check(Map<String,String> row, String ref, String counted, double freq,
                              double beta, double se, double logP) {
        assertEquals(ref, row.get("ALLELE0"));
        assertEquals(counted, row.get("ALLELE1"));
        assertEquals(freq, Double.parseDouble(row.get("A1FREQ")), 1e-12);
        assertEquals(beta, Double.parseDouble(row.get("BETA")), 1e-9);
        assertEquals(se, Double.parseDouble(row.get("SE")), 1e-9);
        assertEquals(beta*beta/(se*se), Double.parseDouble(row.get("CHISQ")), 1e-9);
        assertEquals(logP, Double.parseDouble(row.get("LOG10P")), 1e-9);
    }

    @Test void alignsReversedPredictionsAndUsesTheNullScoreVariance() throws IOException {
        var rows = results(run(0, "intercept", "last"));
        // Centered y'y = 130.875, both g'g = 4.875, df = 7. For prediction vector p:
        // beta = (g'y - sy*g'p)/g'g; SE² = (y'y - 2*sy*y'p + sy²*p'p)/(df*g'g).
        // rs1 (g'y, g'p, y'p, p'p) = (-4.875, -.2, .5, .6), rs2 = (-1.125, -1.75, 1.5, 1.25).
        check(rows.get("rs1"), "C", "A", 9/16.0, -.8226077251954674, 2.009274615847722, .16606139975258777);
        check(rows.get("rs2"), "T", "G", 7/16.0, 1.321413173770431, 2.0346718151668974, .28730908975045266);
    }

    @Test void firstReferenceReversesBetaAndFrequencyButPreservesTheTest() throws IOException {
        var rows = results(run(0, "swapped", "first", "--rint", "false"));
        check(rows.get("rs1"), "A", "C", 7/16.0, .8226077251954674, 2.009274615847722, .16606139975258777);
        check(rows.get("rs2"), "G", "T", 9/16.0, -1.321413173770431, 2.0346718151668974, .28730908975045266);
    }

    @Test void adjustsPhenotypeAndGenotypeUsingShuffledCovariatePairs() throws IOException {
        var rows = results(run(0, "adjusted", "last", "--covariates", covariate.toString(),
                "--covariate-columns", "X"));
        // Projecting on (1,X) is centering within the two groups of four. Residual y'y = 102.75,
        // g'g = 4.75 and 3.75, g'y = -3 and -6.75, and the residual degrees of freedom are 6.
        check(rows.get("rs1"), "C", "A", 9/16.0, -.5008977998112092, 2.009574609517147, .09519628249618522);
        check(rows.get("rs2"), "T", "G", 7/16.0, .13117695834546547, 2.2285176037702716, .02087915304428211);
    }

    @Test void rankNormalScoresDependOnOrderRatherThanSpacing() throws IOException {
        var a = results(run(0, "rank", "last", "--rint", "true"));
        writeTrait(new int[]{1, 9, 49, 81, 36, 16, 121, 196});
        var b = results(run(0, "squared", "last", "--rint", "true"));
        for (String id : a.keySet())
            for (String field : List.of("BETA", "SE", "CHISQ", "LOG10P"))
                assertEquals(Double.parseDouble(a.get(id).get(field)), Double.parseDouble(b.get(id).get(field)), 1e-9);
    }

    @Test void rejectsDuplicateOrUnmatchedPredictionKeys() throws IOException {
        Files.writeString(loco, HEADER.replace("A_i_8", "A_i_7") + CHR2 + CHR1);
        run(2, "duplicate", "last");
        Files.writeString(loco, HEADER.replace("A_i_8", "B_i_8") + CHR2 + CHR1);
        run(2, "unmatched", "last");
    }

    @Test void equalJoinedKeyCannotSubstituteForADifferentSamplePair() throws IOException {
        // Both (A,i_1) and (A_i,1) produce A_i_1. The phenotype and FAM pairs must still agree.
        Files.writeString(phenotype, Files.readString(phenotype).replace("A\ti_1\t", "A_i\t1\t"));
        run(2, "ambiguous", "last");
    }

    @Test void duplicateTraitPairCannotBeSilentlyDropped() throws IOException {
        Files.writeString(phenotype, Files.readString(phenotype) + "A\ti_1\t1\n");
        run(2, "duplicate-pair", "last");
    }

    @Test void missingPredictionChromosomeCannotPublishTheFirstVariant() throws IOException {
        Files.writeString(loco, HEADER + CHR1);
        run(2, "partial", "last");
    }

    @Test void rejectsVariationOnlyInExcludedSamples() throws IOException {
        writeTrait(new int[]{12, 7, 7, 7, 7, 7, 7, 7});
        Files.writeString(covariate, Files.readString(covariate).replace("A\ti_1\t0\n", "A\ti_1\tNA\n"));
        run(2, "retainedConstant", "last", "--covariates", covariate.toString(), "--covariate-columns", "X");
    }

    @Test void largeOffsetDoesNotAlterTheScoreOrStandardError() throws IOException {
        var expected = results(run(0, "unshifted", "last"));
        var shifted = new StringBuilder("FID IID Y\n");
        for (int i = 0; i < Y.length; i++)
            shifted.append("A i_").append(i + 1).append(' ').append(100_000_000_000_000L + Y[i]).append('\n');
        Files.writeString(phenotype, shifted);
        assertEquals(expected, results(run(0, "shifted", "last")));
    }

    @Test void rejectsATraitFullyExplainedByTheCovariates() throws IOException {
        writeTrait(new int[]{101, 101, 101, 101, 102, 102, 102, 102});
        run(2, "explained", "last", "--covariates", covariate.toString(), "--covariate-columns", "X");
    }

    @Test void rejectsAConstantTrait() throws IOException {
        writeTrait(new int[]{7, 7, 7, 7, 7, 7, 7, 7});
        run(2, "constant", "last");
    }

    @Test void unavailablePredictionFileSkipsAnalysis() {
        loco = dir.resolve("missing.loco");
        run(3, "absent", "last");
    }

    @Test void unsupportedOptionsAreNeverIgnored() {
        run(2, "binary", "last", "--trait", "binary");
        run(2, "unsupported", "last", "--anything", "1");
    }

    @Test void categoricalDesignAndContinuousBinaryIndicatorGiveTheSameProjection() throws IOException {
        var numeric = results(run(0, "numeric", "last", "--covariates", covariate.toString(),
                "--covariate-columns", "X"));
        Files.writeString(covariate, Files.readString(covariate).replace("\t0\n", "\tsiteA\n")
                .replace("\t1\n", "\tsiteB\n"));
        var categorical = results(run(0, "categorical", "last", "--covariates", covariate.toString(),
                "--covariate-columns", "X", "--categorical", "X"));
        assertEquals(numeric, categorical);
    }

    @Test void missingGenotypesUseObservedFrequencyAndObservedN() throws IOException {
        // Replace one 2-copy genotype in rs1 with a missing call.
        Path bed = Path.of(prefix + ".bed");
        byte[] bytes = Files.readAllBytes(bed);
        bytes[3] |= 1;
        Files.write(bed, bytes);
        Path out = run(0, "imputed", "last");
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "N", "A1FREQ")) {
            var rows = table.getRecords();
            assertEquals("7", rows.get(0).get("N"));
            assertEquals(.5, Double.parseDouble(rows.get(0).get("A1FREQ")), 1e-14);
            assertEquals("8", rows.get(1).get("N"));
        }
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Mean-imputed 1"));
    }

    @Test void filtersMonomorphicVariantAndRejectsACompletelyUntestableFile() throws IOException {
        Path bed = Path.of(prefix + ".bed");
        byte[] bytes = Files.readAllBytes(bed);
        bytes[3] = bytes[4] = 0;
        Files.write(bed, bytes);
        Path out = run(0, "exclusion", "last");
        assertTrue(Files.readString(out.resolve("excluded.tsv")).contains("MONOMORPHIC"));
        assertEquals(2, Files.readAllLines(out.resolve("results.tsv")).size());
        bytes[5] = bytes[6] = 0x55;
        Files.write(bed, bytes);
        run(2, "empty", "last");
    }

    @Test void incompleteCasesAreDroppedBeforeGenotypeCountingAndPredictionMatching() throws IOException {
        Files.writeString(phenotype, Files.readString(phenotype).replace("A\ti_1\t1\n", "A\ti_1\tNA\n"));
        Files.writeString(covariate, Files.readString(covariate).replace("A\ti_8\t1\n", "A\ti_8\tNA\n"));
        Files.writeString(loco, HEADER + CHR1.replace("1 .4 ", "1 NA ") + CHR2);
        Path out = run(0, "complete", "last", "--covariates", covariate.toString(), "--covariate-columns", "X");
        try (var table = AnalysisFileSupport.open(out.resolve("results.tsv"), "N", "A1FREQ")) {
            var rows = table.getRecords();
            assertEquals("6", rows.get(0).get("N"));
            assertEquals(.5, Double.parseDouble(rows.get(0).get("A1FREQ")), 1e-14);
        }
    }

    @Test void rejectsCollinearityAndSexChromosomes() throws IOException {
        Files.writeString(covariate, Files.readString(covariate).replace("\t1\n", "\t0\n"));
        run(2, "collinear", "last", "--covariates", covariate.toString(), "--covariate-columns", "X");
        Path bim = Path.of(prefix + ".bim");
        Files.writeString(bim, Files.readString(bim).replace("2 rs2", "23 rs2"));
        Files.writeString(loco, HEADER + CHR1 + CHR2.replace("2 .25", "23 .25"));
        run(2, "excluded-chr", "last");
    }
}
