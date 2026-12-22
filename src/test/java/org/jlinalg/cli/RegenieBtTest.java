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

class RegenieBtTest {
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
        var args = new ArrayList<>(List.of("--method", "bt-java", "--genotypes", prefix.toString(),
                "--phenotype-columns", "Y", "--out", out.toString()));
        var extra = List.of(options);
        if (!extra.contains("--model")) args.addAll(List.of("--phenotypes", phenotype.toString(), "--loco", loco.toString()));
        if (!extra.contains("--allele-order")) args.addAll(List.of("--allele-order", "last"));
        if (!extra.contains("--min-mac")) args.addAll(List.of("--min-mac", "1"));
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
                assertEquals("ADD", row.get("TEST"));
                rows.add(row.toMap());
            }
            return rows;
        }
    }

    private static void score(Map<String,String> row, double u, double info, double logP) {
        assertEquals("SCORE", row.get("CORRECTION"));
        assertEquals(u / info, Double.parseDouble(row.get("BETA")), 1e-8);
        assertEquals(1 / Math.sqrt(info), Double.parseDouble(row.get("SE")), 1e-8);
        assertEquals(u * u / info, Double.parseDouble(row.get("CHISQ")), 1e-8);
        assertEquals(logP, Double.parseDouble(row.get("LOG10P")), 1e-8);
        assertEquals(logP, Double.parseDouble(row.get("SCORE_LOG10P")), 1e-8);
    }

    @Test void computesNullInformationAndPreservesBimOrder() throws IOException {
        var rows = results(run(0, "unadjusted"));
        assertEquals(2, rows.size());
        for (int i = 0; i < 2; i++) {
            var row = rows.get(i);
            assertEquals("rs" + (i+1), row.get("ID"));
            assertEquals(Integer.toString(i+1), row.get("CHROM"));
            assertEquals(Integer.toString(101*(i+1)), row.get("GENPOS"));
            assertEquals("8", row.get("N"));
            assertEquals(i == 0 ? "C" : "T", row.get("ALLELE0"));
            assertEquals(i == 0 ? "A" : "G", row.get("ALLELE1"));
            assertEquals((i == 0 ? 9 : 7) / 16.0, Double.parseDouble(row.get("A1FREQ")), 1e-14);
            // Four cases, so p = 1/2. Both centered sums of squares are 39/8.
            score(row, i == 0 ? .5 : -.5, 39/32.0, .1866772873370337);
        }
    }

    @Test void firstReferenceReversesEffectAndFrequency() throws IOException {
        var row = results(run(0, "swapped", "--allele-order", "first")).get(0);
        assertEquals("A", row.get("ALLELE0"));
        assertEquals("C", row.get("ALLELE1"));
        assertEquals(7/16.0, Double.parseDouble(row.get("A1FREQ")), 1e-14);
        score(row, -.5, 39/32.0, .1866772873370337);
    }

    @Test void usesChromosomeSpecificFixedOffsetsWithReversedSampleOrder() throws IOException {
        String plus = (" " + Math.log(3)).repeat(4), minus = (" " + -Math.log(3)).repeat(4);
        Files.writeString(loco, HEADER + "2" + plus + minus + "\n1" + minus + plus + "\n");
        var rows = results(run(0, "offset"));
        // In FAM order the first four null probabilities are 3/4 on chr1, 1/4 on chr2.
        // Only the intercept is fitted. Projecting out the offset would change both tests.
        score(rows.get(0), .25, 117/128.0, .10033483026949862);
        score(rows.get(1), -1.25, 117/128.0, .7188233754802019);
    }

    @Test void projectsWithLogisticWeightsForUnequalNullVariances() throws IOException {
        writeTrait(1, 1, 0, 0, 0, 1, 0, 0);
        Files.writeString(loco, HEADER + CHR2 + "1" + (" " + -Math.log(3)).repeat(4) + " 0 0 0 0\n");
        // Risks (1/2 x 4, 1/4 x 4) sum to 3. Information = 27/8 - 2^2 / (7/4).
        score(results(run(0, "weights")).get(0), .5, 61/56.0, .19935938819843577);
    }

    @Test void adjustsForNumericOrCategoricalSiteAfterMatchingSamplePairs() throws IOException {
        var numeric = results(run(0, "numeric", "--covariates", covariates.toString(), "--covariate-columns", "X"));
        Files.writeString(covariates, Files.readString(covariates).replace("\t0\n", "\tsiteA\n")
                .replace("\t1\n", "\tsiteB\n"));
        var categorical = results(run(0, "categorical", "--covariates", covariates.toString(),
                "--covariate-columns", "X", "--categorical", "X"));
        for (var rows : List.of(numeric, categorical)) {
            // Site-specific risks 3/4 and 1/4. Both markers have U=1/4 after adjustment.
            score(rows.get(0), .25, 57/64.0, .10177876455820237);
            score(rows.get(1), .25, 45/64.0, .11600120425267536);
        }
    }

    @Test void codingMustBeExplicitForOneTwoInput() throws IOException {
        var zeroOne = results(run(0, "explicit", "--binary-coding", "0/1"));
        writeTrait(2, 2, 2, 1, 1, 2, 1, 1);
        run(2, "wrong-coding");
        assertEquals(zeroOne, results(run(0, "one-two", "--binary-coding", "1/2")));
    }

    @Test void observesSevenCallsAndImputesTheEighthAtTheObservedMean() throws IOException {
        writeBed(0xe1, 0x8e); // First A1 count is missing, with observed mean 1.
        var row = results(run(0, "imputed")).get(0);
        assertEquals("7", row.get("N"));
        assertEquals(.5, Double.parseDouble(row.get("A1FREQ")), 1e-14);
        score(row, 0, 1, 0);
    }

    @Test void excludesIncompleteSamplesBeforeCheckingLocoAndCountingAlleles() throws IOException {
        Files.writeString(phenotype, Files.readString(phenotype).replace("A\ti_1\t1\n", "A\ti_1\tNA\n"));
        Files.writeString(covariates, Files.readString(covariates).replace("A\ti_8\t1\n", "A\ti_8\tNA\n"));
        Files.writeString(loco, HEADER + CHR2 + "1 NA 0 0 0 0 0 0 NA\n");
        var row = results(run(0, "complete", "--covariates", covariates.toString(), "--covariate-columns", "X")).get(0);
        assertEquals("6", row.get("N"));
        assertEquals(.5, Double.parseDouble(row.get("A1FREQ")), 1e-14);
        score(row, 0, 8/9.0, 0);
    }

    private void separated(String correction, String label, double beta, double lrt, double logP) throws IOException {
        writeBed(0xc0, 0xf3); // Two copies for each case, zero for each control.
        var rows = results(run(0, "corrected", "--correction", correction, "--p-threshold", ".05",
                "--firth-se", "true"));
        var row = rows.get(0);
        assertEquals(label, row.get("CORRECTION"));
        // Uncorrected U=4, information=2. Preserve its original score P after correction.
        assertEquals(2.3299643869581086, Double.parseDouble(row.get("SCORE_LOG10P")), 1e-8);
        assertEquals(beta, Double.parseDouble(row.get("BETA")), 1e-5);
        assertEquals(lrt, Double.parseDouble(row.get("CHISQ")), 1e-6);
        assertEquals(logP, Double.parseDouble(row.get("LOG10P")), 1e-6);
        assertEquals(beta / Math.sqrt(lrt), Double.parseDouble(row.get("SE")), 1e-5);
        // rs2 misses the threshold, so both the estimate and statistic stay on the score scale.
        score(rows.get(1), -.5, 39/32.0, .1866772873370337);
    }

    @Test void approximateFirthKeepsFixedNullOffsetUnderSeparation() throws IOException {
        // With centered dosages +/-1 and p=logistic(beta), penalize only the marker.
        // Maximize 8 log(p) + log(p(1-p))/2 at p=17/18 against p=1/2.
        separated("firth-approx", "FIRTH_APPROX", Math.log(17),
                17*Math.log(17/9.0) + Math.log(1/9.0), 2.4769277729681294);
    }

    @Test void fullFirthIncludesInterceptInBothDeterminants() throws IOException {
        // The symmetric fit gives intercept zero. With two parameters the penalty
        // becomes log(p(1-p)) up to a constant, shifting the optimum to p=9/10.
        separated("firth", "FIRTH", Math.log(9), 18*Math.log(1.8) + 2*Math.log(.2), 2.176244294452538);
    }

    @Test void rejectsIncompatibleOrInvalidOptions() {
        run(2, "rank", "--rint", "true");
        run(2, "coding", "--binary-coding", "yes/no");
        run(2, "bad-threshold", "--correction", "firth-approx", "--p-threshold", "0");
        run(2, "high-threshold", "--correction", "firth", "--p-threshold", "1.1");
        run(2, "no-correction", "--p-threshold", ".05");
        run(2, "no-firth", "--firth-se", "true");
    }

    @Test void correctionAndCarrierSwitchMustAgree() {
        run(2, "wrong", "--correction", "firth", "--p-threshold", ".05", "--approx-carriers", "true");
        run(2, "one", "--correction", "firth", "--p-threshold", "1");
        run(2, "absent", "--correction", "firth-approx");
        run(2, "spa", "--correction", "spa", "--p-threshold", ".05");
        run(2, "nonfinite", "--correction", "firth", "--p-threshold", "NaN");
    }

    @Test void sparseRestrictionChangesOnlyTheCorrectedFit() throws IOException {
        // Four nonzero calls, all in cases. The unrestricted marker is +/-1.
        // On the carrier subset p = 9/10 under the one-dimensional Firth penalty.
        writeBed(0xc0, 0xf3);
        var row = results(run(0, "sparse", "--correction", "firth-approx", "--p-threshold", ".05",
                "--approx-carriers", "true", "--no-log", "--no-config")).get(0);
        assertEquals("FIRTH_APPROX", row.get("CORRECTION"));
        assertEquals(Math.log(9), Double.parseDouble(row.get("BETA")), 1e-6);
        assertEquals(1 / Math.sqrt(4 * .09), Double.parseDouble(row.get("SE")), 1e-6);
        assertEquals(2.3299643869581086, Double.parseDouble(row.get("SCORE_LOG10P")), 1e-8);
    }

    @Test void rejectsSingleClassAndFractionalPhenotypes() throws IOException {
        writeTrait(1, 1, 1, 1, 1, 1, 1, 1);
        run(2, "cases");
        writeTrait(0, 0, 0, 0, 0, 0, 0, 0);
        run(2, "controls");
        writeTrait(Y);
        Files.writeString(phenotype, Files.readString(phenotype).replace("A\ti_1\t1\n", "A\ti_1\t0.5\n"));
        run(2, "fractional");
    }

    @Test void rejectsCollinearOrPerfectlyPredictiveNullDesign() throws IOException {
        Files.writeString(covariates, Files.readString(covariates).replace("\t1\n", "\t0\n"));
        run(2, "collinear", "--covariates", covariates.toString(), "--covariate-columns", "X");
        Files.writeString(covariates, Files.readString(phenotype).replace("\tY\n", "\tX\n"));
        run(2, "predictive", "--covariates", covariates.toString(), "--covariate-columns", "X");
    }

    @Test void skipsUnavailableLocoButRejectsIncompleteOrAmbiguousLoco() throws IOException {
        Files.writeString(loco, HEADER + CHR1);
        run(2, "missing-chromosome");
        Files.writeString(loco, HEADER + CHR1 + CHR2.replace("2 0 ", "2 NA "));
        run(2, "missing-value");
        Files.writeString(loco, HEADER.replace("A_i_7", "A_i_8") + CHR2 + CHR1);
        run(2, "duplicate");
        loco = dir.resolve("missing.loco");
        run(3, "unavailable");
    }

    @Test void doesNotConflateDifferentFidIidPairsWithTheSameJoinedKey() throws IOException {
        Files.writeString(phenotype, Files.readString(phenotype).replace("A\ti_1\t", "A_i\t1\t"));
        run(2, "collision");
    }

    @Test void reportsExcludedVariantsAndRejectsAnEmptyScan() throws IOException {
        writeBed(0, 0);
        Path out = run(0, "mixed");
        var rows = results(out);
        assertEquals(1, rows.size());
        assertEquals("rs2", rows.get(0).get("ID"));
        assertTrue(Files.readString(out.resolve("excluded.tsv")).contains("MONOMORPHIC"));
        run(2, "mac", "--min-mac", "8");
    }

    @Test void acceptsMatchingSealedModelAndRejectsMismatchesOrTampering() throws IOException {
        Path model = Files.createDirectory(dir.resolve("step one"));
        Path values = Files.copy(phenotype, model.resolve("phenotypes.tsv"));
        Path index = Files.writeString(model.resolve("predictions.list"), "Y predictions/p0.loco\n");
        Path prediction = Files.copy(loco, Files.createDirectory(model.resolve("predictions")).resolve("p0.loco"));
        Path metadata = model.resolve("regenie-model.json");
        Files.writeString(metadata, """
                {
                  "schema_version":1,"engine":"REGENIE","version":"%s",
                  "trait":"binary","binary_coding":"0/1","rint":false,"missing":"per-trait",
                  "phenotype_columns":["Y"],"covariate_columns":[],"categorical":[],
                  "genome_build":"b37","fit_allele_order":"last",
                  "files_sha256":{"phenotypes.tsv":"%s","predictions.list":"%s","predictions/p0.loco":"%s"}
                }
                """.formatted(RegenieRuntime.VERSION, FollowupSupport.hash(values),
                        FollowupSupport.hash(index), FollowupSupport.hash(prediction)));
        String[] args = {"--model", model.toString(), "--genome-build", "b37"};
        assertEquals(results(run(0, "direct")), results(run(0, "sealed", args)));
        run(2, "build", "--model", model.toString(), "--genome-build", "b38");
        run(2, "override", "--model", model.toString(), "--genome-build", "b37", "--binary-coding", "1/2");
        Files.writeString(prediction, HEADER + CHR2 + CHR1.replace("1 0 ", "1 .25 "));
        run(2, "edited", args);
    }
}
