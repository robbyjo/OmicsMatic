/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

class PlinkScoreTotalsTest {
    private static final String HEADER =
            "#FID\tIID\tALLELE_CT\tDENOM\tNAMED_ALLELE_DOSAGE_SUM\tBETA_AVG\tBETA_SUM\n";
    private static final String A = "F\t001\t2\t2\t1\t0.5\t1";
    private static final String B = "F\t002\t2\t2\t0.7\t-0.5\t-1";
    @TempDir Path dir;
    private final Map<Integer,Path> reports = new LinkedHashMap<>();
    private final Map<Integer,Integer> counts = new LinkedHashMap<>();
    private final Map<String,Object> manifest = new LinkedHashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private void add(int chr, int variants, String... rows) throws IOException {
        Path path = dir.resolve(chr + ".sscore");
        reports.put(chr, Files.writeString(path, HEADER + String.join("\n", rows)));
        counts.put(chr, variants);
    }

    private List<String> run(String missing, String mode) throws IOException {
        PlinkScoreTotals.combine(reports, counts, missing, mode, dir, manifest, warnings);
        return Files.readAllLines(dir.resolve("scores.tsv"));
    }

    private void rejected(String missing, String mode) {
        assertThrows(IOException.class, () -> run(missing, mode));
        assertFalse(Files.exists(dir.resolve("scores.tsv")));
        assertTrue(manifest.isEmpty());
    }

    @Test void joinsBothIdsInNumericChromosomeOrderAndScalesSumsOnlyOnce() throws IOException {
        add(10, 1, "C\t03\t0\t2\t0\t1\t2", "A\t01\t2\t2\t0.75\t0.5\t1", "B\t01\t2\t2\t1\t1\t2");
        add(2, 2, "A\t01\t2\t4\t1.5\t0.75\t3", "B\t01\t4\t4\t2\t-0.5\t-2", "C\t03\t0\t4\t0\t1.5\t6");
        assertEquals(List.of("FID\tIID\tALLELE_CT\tDENOM\tBETA_SUM\tZ",
                "A\t01\t4\t6\t4.0\t0.0", "B\t01\t6\t6\t0.0\t-1.0", "C\t03\t0\t6\t8.0\t1.0"),
                run("mean", "sample"));
        assertEquals(3, manifest.get("score_samples"));
        assertEquals(3L, manifest.get("score_variants"));
        assertEquals(3, manifest.get("score_normalization_n"));
        assertEquals(4.0, manifest.get("score_mean"));
        assertEquals(4.0, manifest.get("score_sd"));
        assertEquals(1, manifest.get("score_zero_observed"));
        assertEquals(0, manifest.get("score_zero_denom"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("mean imputation")));
    }

    @Test void excludesOnlyZeroTotalDenominatorsAndKeepsTrueZeroScores() throws IOException {
        add(1, 1, A, B, "F\t003\t0\t0\t0\tnan\t0", "F\t004\t2\t2\t0\t0\t0");
        add(22, 1, "F\t004\t0\t0\t0\tNA\t0", "F\t003\t0\t0\t0\tNaN\t0",
                "F\t002\t2\t2\t0\t0\t0", "F\t001\t0\t0\t0\tnan\t0");
        var result = run("omit", "population");
        assertEquals(Math.sqrt(1.5), Double.parseDouble(result.get(1).split("\t")[5]), 1e-14);
        assertEquals(-Math.sqrt(1.5), Double.parseDouble(result.get(2).split("\t")[5]), 1e-14);
        assertEquals("F\t003\t0\t0\t0.0\tNA", result.get(3));
        assertEquals("F\t004\t2\t2\t0.0\t0.0", result.get(4));
        assertEquals(3, manifest.get("score_normalization_n"));
        assertEquals(1, manifest.get("score_zero_denom"));
        assertEquals(Math.sqrt(2.0 / 3), manifest.get("score_sd"));
        assertTrue(warnings.stream().anyMatch(w -> w.contains("zero total DENOM")));
    }

    @Test void rawTotalsAllowOneRowOrAllMissing() throws IOException {
        add(3, 1, "0\t01\t0\t0\t0\tNA\t0");
        assertEquals("0\t01\t0\t0\t0.0\tNA", run("omit", "none").get(1));
        assertEquals(0, manifest.get("score_normalization_n"));
        assertFalse(manifest.containsKey("score_sd"));
        assertFalse(warnings.isEmpty());
    }

    @Test void finiteSmallContributionSurvivesCancellation() throws IOException {
        add(1, 1, "F\t001\t2\t2\t1\t5e15\t1e16");
        add(2, 1, A);
        add(3, 1, "F\t001\t2\t2\t1\t-5e15\t-1e16");
        assertEquals("F\t001\t6\t6\t1.0\tNA", run("mean", "none").get(1));
    }

    @Test void standardizationRetainsDifferencesThatRoundAwayInTheMean() throws IOException {
        add(1, 1, "F\t001\t2\t2\t1\t5e15\t1e16", "F\t002\t2\t2\t1\t5e15\t1e16");
        add(2, 1, "F\t001\t2\t2\t0\t0\t0", "F\t002\t2\t2\t2\t1\t2");
        var result = run("omit", "population");
        assertEquals(-1.0, Double.parseDouble(result.get(1).split("\t")[5]));
        assertEquals(1.0, Double.parseDouble(result.get(2).split("\t")[5]));
        assertEquals(1.0, manifest.get("score_sd"));
    }

    @ParameterizedTest
    @ValueSource(doubles = {1e200, 1e-200})
    void squaresInScaledCoordinates(double size) throws IOException {
        add(1, 1, "F\t001\t2\t2\t1\t" + size / 2 + "\t" + size,
                "F\t002\t2\t2\t1\t" + -size / 2 + "\t" + -size);
        var result = run("mean", "population");
        assertEquals(size, manifest.get("score_sd"));
        assertTrue(result.get(1).endsWith("\t1.0"));
        assertTrue(result.get(2).endsWith("\t-1.0"));
    }

    @Test void usesPrintedSumWhenAverageIsIndependentlyRounded() throws IOException {
        add(1, 3, "F\t01\t6\t6\t3.33333\t0.166667\t1");
        assertEquals("F\t01\t6\t6\t1.0\tNA", run("mean", "none").get(1));
    }

    @Test void keepsThePrintedMeanImputedSumFromPlinkEvenWhenThereAreNoCalls() throws IOException {
        add(1, 2, "F\t01\t0\t4\t0\t-0.18714\t-0.748558");
        assertEquals("F\t01\t0\t4\t-0.748558\tNA", run("mean", "none").get(1));
        assertEquals(1, manifest.get("score_zero_observed"));
        assertEquals(0, manifest.get("score_zero_denom"));
    }

    @Test void alleleAndDenominatorTotalsUseLongArithmetic() throws IOException {
        for (int chr : List.of(1, 22)) add(chr, 600_000_000,
                "F\t01\t1200000000\t1200000000\t1.2e9\t0\t0");
        assertEquals("F\t01\t2400000000\t2400000000\t0.0\tNA", run("mean", "none").get(1));
    }

    @Test void rejectsNonfiniteAggregateEvenWithoutStandardization() throws IOException {
        for (int chr : List.of(1, 2)) add(chr, 1, "F\t01\t2\t2\t1\t5e307\t1e308");
        rejected("mean", "none");
    }

    @ParameterizedTest
    @ValueSource(strings = {"sample", "population"})
    void requiresTwoEligibleRowsAndPositiveVariation(String standardize) throws IOException {
        add(1, 1, A);
        rejected("mean", standardize);
        add(1, 1, A, "F\t002\t0\t0\t0\tNA\t0");
        rejected("omit", standardize);
        add(1, 1, A, "F\t002\t2\t2\t1\t0.5\t1");
        rejected("mean", standardize);
    }

    @Test void detectsDuplicateMissingAndSubstitutedParticipants() throws IOException {
        add(1, 1, A, A);
        rejected("mean", "none");
        add(1, 1, A, B);
        add(2, 1, A, A);
        rejected("mean", "none");
        add(2, 1, A);
        rejected("mean", "none");
        add(2, 1, A, B.replace("F", "X"));
        rejected("mean", "none");
        add(2, 1, A, B.replace("002", "2"));
        rejected("mean", "none");
    }

    @Test void requiresMatchingVariantCountsAndEligibleAutosomes() throws IOException {
        rejected("mean", "sample");
        for (int chr : List.of(0, 23)) {
            add(chr, 1, A);
            rejected("mean", "none");
            reports.clear();
            counts.clear();
        }
        add(2, 0, A);
        rejected("mean", "none");
        counts.clear();
        counts.put(1, 1);
        rejected("mean", "none");
    }

    @Test void refusesEmptyFilesWrongHeadersAndWrongOptions() throws IOException {
        add(1, 1);
        rejected("mean", "none");
        Files.writeString(reports.get(1), HEADER.replace("BETA_SUM", "BETA_AVG") + A);
        rejected("mean", "none");
        add(1, 1, A, B);
        rejected("drop", "sample");
        rejected("mean", "sd");
    }

    @ParameterizedTest
    @ValueSource(strings = {"", "\t01\t2\t2\t1\t1\t2", "A\t\t2\t2\t1\t1\t2",
            "A\t01 \t2\t2\t1\t1\t2", "A\t01\t2\t2\t1\t1", "A\t01\t2\t2\t1\t1\t2\textra",
            "A\t01\t1\t2\t1\t1\t2", "A\t01\t4\t2\t1\t1\t2", "A\t01\t2\t4\t1\t1\t4",
            "A\t01\t-2\t2\t1\t1\t2", "A\t01\t2.0\t2\t1\t1\t2", "A\t01\t2\t+2\t1\t1\t2",
            "A\t01\t2\t2\t2.01\t0\t0", "A\t01\t2\t2\t-1\t1\t2", "A\t01\t0\t2\t1\t1\t2",
            "A\t01\t2\t2\t1\t0.51\t1", "A\t01\t2\t2\t1\tNA\t2", "A\t01\t2\t2\tNaN\t1\t2",
            "A\t01\t2\t2\t1\t1\tNaN", "A\t01\t2\t2\t1\t1\tInfinity", "A\t01\t2\t2\t1\t1\t1e500",
            "A\t01\t2\t2\t1\t1\t2f", "A\t01\t2\t2\t1\t1\t0x1p1", "A\t01\t2\t2\t1\t0\t1e-500"})
    void rejectsInvalidReportFields(String row) throws IOException {
        add(1, 1, row);
        rejected("mean", "none");
    }

    @ParameterizedTest
    @ValueSource(strings = {"0\t2\t0\t1\t2", "2\t0\t0\tNA\t0", "0\t0\t0\tNA\t2",
            "0\t0\t0\t1\t0", "0\t0\t0\tNA\tNA"})
    void validatesOmittedDosagesAndUndefinedAverages(String values) throws IOException {
        add(1, 1, "F\t001\t" + values);
        rejected("omit", "none");
    }

    @Test void refusesToOverwriteAnExistingOutput() throws IOException {
        add(1, 1, A, B);
        Path file = Files.writeString(dir.resolve("scores.tsv"), "prior data");
        assertThrows(IOException.class, () -> run("mean", "sample"));
        assertEquals("prior data", Files.readString(file));
    }
}
