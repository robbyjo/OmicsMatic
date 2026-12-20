/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class PlinkScoreAdjustmentTest {
    @TempDir Path dir;
    private final Map<String,Object> manifest = new HashMap<>();
    private static final String HEADER = "FID\tIID\tALLELE_CT\tDENOM\tBETA_SUM\tZ\n";
    private static final String SCORES = HEADER + "a\t1\t2\t2\t2.00\tNA\nb\t1\t2\t2\t-3\tNA\n"
            + "a\t2\t2\t2\t7\tNA\nb\t2\t2\t2\t5\tNA\na\t3\t2\t2\t-1\tNA\n"
            + "b\t3\t0\t2\t0\tNA\nc\t3\t2\t2\t8\tNA\n";
    private static final String PC_HEADER = "FID\tIID\tPC1\tPC2\n";
    private static final String PCS = PC_HEADER + "a\t3\t5\t7\nc\t3\t1\t1\nb\t1\t2\t-1\nb\t2\t-1\t2\n"
            + "a\t2\t8\t0\nb\t3\t3\t2\na\t1\t-1\t3\n";

    private void adjust(String scores, String pcs, String mode) throws IOException {
        Files.writeString(dir.resolve("scores.tsv"), scores);
        Path file = Files.writeString(dir.resolve("pcs.tsv"), pcs);
        PlinkScoreAdjustment.adjust(file, dir, mode, manifest);
    }

    @ParameterizedTest @ValueSource(strings = {"sample", "population"})
    void exactRationalRegressionWithShuffledPcRowsAndRepeatedIids(String mode) throws IOException {
        adjust(SCORES, PCS, mode);
        // Exact rational elimination of the integer normal equations, independent of the QR fit.
        double[] b = {58334, 752, -7152};
        double[] e = {-460, -120489, 60481, 45887, -29863, -46286, 90730};
        double sd = Math.sqrt(1769052.0 / 17833 / (mode.equals("sample") ? 6 : 7));
        var coefs = Files.readAllLines(dir.resolve("coefficients.tsv"));
        assertEquals(4, coefs.size());
        assertEquals("TERM\tESTIMATE", coefs.get(0));
        for (int j = 0; j < b.length; j++) {
            String[] f = coefs.get(j + 1).split("\t");
            assertEquals(j == 0 ? "(Intercept)" : "PC" + j, f[0]);
            assertEquals(b[j] / 17833, Double.parseDouble(f[1]), 1e-12);
        }
        var adjusted = Files.readAllLines(dir.resolve("adjusted.tsv"));
        assertEquals(8, adjusted.size());
        assertEquals("FID\tIID\tBETA_SUM\tRESIDUAL\tZ", adjusted.get(0));
        for (int i = 0; i < e.length; i++) {
            String[] raw = SCORES.split("\n")[i + 1].split("\t");
            String[] f = adjusted.get(i + 1).split("\t");
            assertEquals(5, f.length);
            assertEquals(raw[0], f[0]);
            assertEquals(raw[1], f[1]);
            assertEquals(raw[4], f[2]);
            assertEquals(e[i] / 17833, Double.parseDouble(f[3]), 1e-12);
            assertEquals(e[i] / 17833 / sd, Double.parseDouble(f[4]), 1e-12);
        }
        assertEquals(7, manifest.get("score_adjustment_n"));
        assertEquals(2, manifest.get("score_adjustment_pcs"));
        assertEquals(4, manifest.get("score_adjustment_df"));
        assertEquals(mode, manifest.get("score_adjustment_standardize"));
        assertEquals(sd, (double) manifest.get("score_residual_sd"), 1e-12);
        assertEquals(0, (double) manifest.get("score_residual_mean"), 1e-12);
        assertEquals(SCORES, Files.readString(dir.resolve("scores.tsv")));
    }

    private static int sign(int row, int column) {
        return (Integer.bitCount(row & column) & 1) == 0 ? 1 : -1;
    }

    @ParameterizedTest @ValueSource(ints = {1, 10, 30})
    void orthogonalModelWithKnownResidualAndDifferentUnits(int k) throws IOException {
        var pcs = new StringBuilder("FID\tIID");
        var scores = new StringBuilder(HEADER);
        for (int j = 1; j <= k; j++) pcs.append("\tPC").append(j);
        pcs.append('\n');
        for (int i = 0; i < 32; i++) {
            int score = 5 + 2 * sign(i, 31);
            pcs.append("0\t").append(i);
            for (int j = 1; j <= k; j++) {
                pcs.append('\t').append(sign(i, j)).append(j % 2 == 0 ? "e-40" : "e40");
                score += j * sign(i, j);
            }
            pcs.append('\n');
            scores.append("0\t").append(i).append("\t2\t2\t").append(score).append("e-100\tNA\n");
        }
        adjust(scores.toString(), pcs.toString(), "population");
        var table = Files.readAllLines(dir.resolve("adjusted.tsv"));
        for (int i = 0; i < 32; i++) {
            String[] f = table.get(i + 1).split("\t");
            assertEquals(2e-100 * sign(i, 31), Double.parseDouble(f[3]), 1e-111);
            assertEquals(sign(i, 31), Double.parseDouble(f[4]), 1e-11);
        }
        assertEquals(31 - k, manifest.get("score_adjustment_df"));
    }

    private void rejected(String scores, String pcs, String mode) {
        assertThrows(IOException.class, () -> adjust(scores, pcs, mode));
        assertFalse(Files.exists(dir.resolve("adjusted.tsv")));
        assertFalse(Files.exists(dir.resolve("coefficients.tsv")));
        assertTrue(manifest.isEmpty());
    }

    @Test void rejectParticipantMismatchesAndInvalidIdsOnEitherSide() {
        rejected(SCORES, PCS + "d\t3\t0\t1\n", "sample");
        rejected(SCORES, PCS + "a\t1\t-1\t3\n", "sample");
        rejected(SCORES, PCS.replace("c\t3", "c\t03"), "sample");
        rejected(SCORES, PCS.replace("c\t3\t1\t1\n", ""), "sample");
        rejected(SCORES + "c\t3\t2\t2\t8\tNA\n", PCS, "sample");
        rejected(SCORES.replace("c\t3", "b\t3"), PCS, "sample");
        rejected(SCORES.replace("c\t3", "\t3"), PCS.replace("c\t3", "\t3"), "sample");
        rejected(SCORES.replace("c\t3", "c \t3"), PCS.replace("c\t3", "c \t3"), "sample");
    }

    @Test void requireRawScoresAndPositiveDenominators() {
        rejected(SCORES.replace("\t0\t2\t0\t", "\t0\t0\t0\t"), PCS, "sample");
        rejected(SCORES.replace("2\t2\t2.00", "4\t2\t2.00"), PCS, "sample");
        rejected(SCORES.replace("\tNA", "\t0.0"), PCS, "sample");
        rejected(SCORES.replace("ALLELE_CT", "CT"), PCS, "sample");
        rejected(SCORES, PCS, "none");
        rejected(HEADER, PC_HEADER, "sample");
    }

    @ParameterizedTest @ValueSource(strings = {"", ".","NA", "NaN", "Infinity", "1e500", "-1e-500",
            "1.5f", "0x1p0", " 1"})
    void rejectMalformedValuesInEitherTable(String value) {
        rejected(SCORES, PCS.replace("a\t2\t8\t", "a\t2\t" + value + "\t"), "sample");
        rejected(SCORES.replace("2.00", value), PCS, "sample");
    }

    @Test void exactlyNamedConsecutivePcColumnsRequired() {
        for (String h : new String[]{"", "FID\tIID\n", "IID\tFID\tPC1\tPC2\n", "FID\tIID\tPC2\tPC1\n",
                "FID\tIID\tPC1\tPC3\n", "FID\tIID\tPC1\tPC1\n", "FID IID PC1 PC2\n"})
            rejected(SCORES, PCS.replace(PC_HEADER, h), "sample");
        rejected(SCORES, PCS.replace("a\t3\t5\t7", "a\t3\t5"), "sample");
    }

    @Test void rejectSingularNearlySingularOrSaturatedDesign() {
        String scores = HEADER + "a\t1\t2\t2\t0\tNA\nb\t1\t2\t2\t1\tNA\nc\t1\t2\t2\t0\tNA\n";
        String pcs = PC_HEADER + "a\t1\t1\t1\nb\t1\t2\t2\nc\t1\t3\t3\n";
        rejected(scores, pcs.replace("3\t3", "3\t1"), "sample");
        scores += "d\t1\t2\t2\t4\tNA\n";
        rejected(scores, pcs + "d\t1\t4\t4\n", "sample");
        rejected(scores, pcs + "d\t1\t4\t4.00000000001\n", "sample");
        rejected(scores, pcs.replace("2\t2", "2\t1").replace("3\t3", "3\t1") + "d\t1\t4\t1\n", "sample");
    }

    @ParameterizedTest @ValueSource(strings = {"0", "0.0000000000001"})
    void rejectPerfectOrNumericallyUnstableFit(String epsilon) {
        String scores = HEADER + "a\t1\t2\t2\t" + epsilon + "\tNA\nb\t1\t2\t2\t1\tNA\nc\t1\t2\t2\t2\tNA\n";
        rejected(scores, "FID\tIID\tPC1\na\t1\t1\nb\t1\t2\nc\t1\t3\n", "sample");
    }

    @Test void preservePriorResults() throws IOException {
        Path file = Files.writeString(dir.resolve("adjusted.tsv"), "prior");
        assertThrows(IOException.class, () -> adjust(SCORES, PCS, "sample"));
        assertEquals("prior", Files.readString(file));
    }
}
