/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.genetics.SnprelateVariantQc.Decision.*;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.IntStream;
import org.jlinalg.genetics.GenesisPcair.Settings;
import org.jlinalg.genetics.GeneticPrincipalComponents.Marker;
import org.jlinalg.genetics.GeneticPrincipalComponents.SampleId;
import org.junit.jupiter.api.Test;

class GenesisPcairTest {
    private static final double NA = Double.NaN;
    private static final Settings TWO = new Settings(2, .125, -.125, .25, .25, 10000);

    private static List<Marker> markers(int m) {
        return IntStream.range(0, m).mapToObj(j -> new Marker("v" + j, "A", "G")).toList();
    }

    private static List<SampleId> samples(int n) {
        // Different families may reuse an IID.
        return IntStream.range(0, n).mapToObj(i -> new SampleId("F" + i, "person")).toList();
    }

    private static double[][] identity(int n) {
        double[][] matrix = new double[n][n];
        for (int i = 0; i < n; i++) matrix[i][i] = .5;
        return matrix;
    }

    private static double[][] paired() {
        var matrix = identity(6);
        matrix[0][2] = matrix[2][0] = .25;
        matrix[1][3] = matrix[3][1] = .25;
        return matrix;
    }

    // Three orthogonal contrasts repeated 3, 2 and 1 times on the four unrelateds.
    // The seventh marker is polymorphic by allele count but contributes no variance.
    private static double[][] panel() {
        return new double[][]{
                {0,NA,0,0,2,2}, {0,NA,0,0,2,2}, {0,NA,0,0,2,2},
                {0,NA,0,2,0,2}, {0,NA,0,2,0,2}, {0,NA,0,2,2,0},
                {1,NA,1,1,1,1}
        };
    }

    private static GenesisPcair.Result fit(double[][] calls, double[][] kin, Settings settings) {
        return GenesisPcair.fit(markers(calls.length), samples(calls[0].length), calls, kin, null, null, settings);
    }

    @Test void fitsTraceOnUnrelatedsAndProjectsDuplicateAndMissingRelative() {
        var calls = panel();
        var result = fit(calls, paired(), TWO);
        assertEquals(List.of("S1","S2"), result.partition().related());
        assertEquals(3.0, result.trace());
        assertEquals(1.5, result.eigenvalue(0), 1e-12);
        assertEquals(1.0, result.eigenvalue(1), 1e-12);
        assertEquals(.5, result.proportion(0), 1e-12);
        assertEquals(1.0/3, result.proportion(1), 1e-12);
        assertTrue(result.maximumResidual() < 1e-11);
        assertEquals(SELECTED_AFTER_QC, result.variants().get(6).pcaDecision());
        for (int i = 0; i < 6; i++) {
            assertEquals(i >= 2, result.unrelated(i));
            assertEquals(i == 1 ? 0 : 7, result.observed(i));
        }
        for (int c = 0; c < 2; c++) {
            double norm = 0, sum = 0;
            for (int i = 2; i < 6; i++) {
                double x = result.coordinate(i,c);
                norm += x*x;
                sum += x;
            }
            assertEquals(1, norm, 1e-12);
            assertEquals(0, sum, 1e-12);
            assertEquals(result.coordinate(2,c), result.coordinate(0,c), 1e-12);
            assertEquals(0.0, result.coordinate(1,c));
        }
        // A missing call on one of three copies of contrast 1 removes 1/3 of PC1 only.
        calls[0][0] = NA;
        var partial = fit(calls, paired(), TWO);
        assertEquals(6, partial.observed(0));
        assertEquals(2*partial.coordinate(2,0)/3, partial.coordinate(0,0), 1e-12);
        assertEquals(partial.coordinate(2,1), partial.coordinate(0,1), 1e-12);
    }

    @Test void variantFiltersAndTheirBoundaryComparisonsUseOnlyUnrelatedCalls() {
        var calls = Arrays.copyOf(panel(), 13);
        calls[7] = new double[]{0,2,0,0,0,0};
        calls[8] = new double[]{2,2,0,0,0,1};
        calls[9] = new double[]{0,2,0,NA,NA,2};
        calls[10] = new double[]{0,2,NA,NA,NA,NA};
        calls[11] = new double[]{2,2,0,0,1,1};
        calls[12] = new double[]{2,NA,0,1,2,NA};
        var fit = fit(calls, paired(), TWO);
        var qc = fit.variants();
        assertEquals(13, qc.size());
        assertTrue(qc.stream().allMatch(v -> v.kingDecision().isEmpty()));
        assertEquals(MONOMORPHIC, qc.get(7).pcaDecision());
        assertEquals(BELOW_MAF, qc.get(8).pcaDecision());
        assertEquals(ABOVE_MISSING_RATE, qc.get(9).pcaDecision());
        assertEquals(NONFINITE_FREQUENCY, qc.get(10).pcaDecision());
        assertEquals(.25, qc.get(11).unrelated().minorAlleleFrequency());
        assertEquals(.25, qc.get(12).unrelated().missingRate());
        assertEquals(new SnprelateVariantQc.Counts(4,3,3), qc.get(12).unrelated().counts());
        assertEquals(SELECTED_AFTER_QC, qc.get(11).pcaDecision());
        assertEquals(SELECTED_AFTER_QC, qc.get(12).pcaDecision());
        var strict = fit(calls, paired(), new Settings(2,.125,-.125,Math.nextUp(.25),Math.nextDown(.25),10000));
        assertEquals(BELOW_MAF, strict.variants().get(11).pcaDecision());
        assertEquals(ABOVE_MISSING_RATE, strict.variants().get(12).pcaDecision());
        for (var row : calls) { row[0] = 2; row[1] = 0; }
        var changed = fit(calls, paired(), TWO);
        assertEquals(qc, changed.variants());
        for (int c = 0; c < 2; c++) {
            assertEquals(fit.eigenvalue(c), changed.eigenvalue(c), 1e-12);
            for (int i = 2; i < 6; i++) assertEquals(fit.coordinate(i,c), changed.coordinate(i,c), 1e-12);
        }
    }

    @Test void estimatedKingAndSuppliedMatrixAgreeAfterIndependentMarkerFilters() {
        var g = panel();
        // Two genetically identical individuals and three further unrelateds.
        var calls = new double[8][5];
        for (int j = 0; j < g.length; j++) {
            calls[j][0] = g[j][0];
            System.arraycopy(g[j], 2, calls[j], 1, 4);
        }
        calls[7] = new double[]{NA,0,1,1,2};
        var estimated = fit(calls, null, TWO);
        assertEquals(List.of("S1"), estimated.partition().related());
        assertEquals(ABOVE_MISSING_RATE, estimated.variants().get(7).kingDecision().orElseThrow());
        assertEquals(SELECTED_AFTER_QC, estimated.variants().get(7).pcaDecision());
        assertEquals(7, estimated.observed(0));
        assertEquals(8, estimated.observed(1));
        var matrix = estimated.kinship();
        assertEquals(.5, matrix[0][1]);
        // Three opposite homozygotes and one common heterozygote.
        assertEquals(.5 - 12.0/4, matrix[1][2]);
        var supplied = fit(calls, matrix, TWO);
        assertEquals(estimated.partition(), supplied.partition());
        assertTrue(supplied.variants().stream().allMatch(v -> v.kingDecision().isEmpty()));
        matrix[0][1] = -10;
        assertEquals(.5, supplied.kinship()[0][1]);
        assertEquals(.5, estimated.kinship()[0][1]);
        for (int c = 0; c < 2; c++) {
            assertEquals(estimated.eigenvalue(c), supplied.eigenvalue(c), 1e-12);
            for (int i = 0; i < 5; i++)
                assertEquals(estimated.coordinate(i,c), supplied.coordinate(i,c), 1e-12);
        }
        // Seven full-cohort KING markers and ten distinct sample pairs.
        assertTrue(assertThrows(IllegalArgumentException.class,
                () -> fit(calls, null, new Settings(2,.125,-.125,.25,.25,69))).getMessage().contains("KING"));
    }

    @Test void strictThresholdsAndMatrixOrderResolveTiesWithoutReorderingScores() {
        var calls = panel();
        for (var row : calls) row[1] = row[3];
        var kin = identity(6);
        kin[0][2] = kin[2][0] = .25;
        kin[0][5] = kin[5][0] = .04;
        var one = new Settings(1,.25,-.125,.25,.25,10000);
        assertTrue(fit(calls, kin, one).partition().related().isEmpty());
        assertTrue(assertThrows(IllegalArgumentException.class, () -> fit(calls, kin,
                new Settings(1,Math.nextDown(.25),-.125,.25,.25,10000))).getMessage().contains("one PC"));

        var div = identity(6);
        div[0][4] = div[4][0] = -.125;
        var equal = GenesisPcair.fit(markers(7), samples(6), calls, kin, div, null, TWO);
        assertEquals(List.of("S1"), equal.partition().related());
        var higher = GenesisPcair.fit(markers(7), samples(6), calls, kin, div, null,
                new Settings(2,.125,Math.nextUp(-.125),.25,.25,10000));
        assertEquals(List.of("S3"), higher.partition().related());
        var swapped = GenesisPcair.fit(markers(7), samples(6), calls, kin, div, new int[]{2,1,0,3,4,5}, TWO);
        assertEquals(List.of("S3"), swapped.partition().related());
        assertTrue(swapped.unrelated(0));
        assertFalse(swapped.unrelated(2));
        var restored = swapped.kinship();
        for (int i = 0; i < 6; i++) assertArrayEquals(kin[i], restored[i]);
        for (int c = 0; c < 2; c++)
            assertEquals(swapped.coordinate(0,c), swapped.coordinate(2,c), 1e-12);
    }

    @Test void malformedInputAndUnavailableFitsAreRejected() {
        var badIds = new ArrayList<>(samples(6));
        badIds.set(0, badIds.get(1));
        var badMarkers = new ArrayList<>(markers(7));
        badMarkers.set(0, new Marker("v1","T","C"));
        assertThrows(IllegalArgumentException.class,
                () -> GenesisPcair.fit(markers(7), badIds, panel(), paired(), null, null, TWO));
        assertThrows(IllegalArgumentException.class,
                () -> GenesisPcair.fit(badMarkers, samples(6), panel(), paired(), null, null, TWO));
        assertThrows(IllegalArgumentException.class,
                () -> GenesisPcair.fit(markers(7), samples(6), panel(), null, paired(), null, TWO));
        assertThrows(IllegalArgumentException.class,
                () -> GenesisPcair.fit(markers(7), samples(6), panel(), paired(), null, new int[]{0,0,2,3,4,5}, TWO));
        var asym = paired();
        asym[0][2] = 0;
        var nonfinite = paired();
        nonfinite[1][1] = NA;
        for (var kin : List.of(asym, nonfinite, identity(5), new double[6][5]))
            assertThrows(IllegalArgumentException.class, () -> fit(panel(), kin, TWO));
        for (double invalid : new double[]{-.1, .5, 3, Double.POSITIVE_INFINITY}) {
            var g = panel();
            g[0][1] = invalid;
            assertThrows(IllegalArgumentException.class, () -> fit(g, paired(), TWO));
        }
        var ragged = panel();
        ragged[1] = new double[5];
        assertThrows(IllegalArgumentException.class, () -> fit(ragged, paired(), TWO));
        assertThrows(IllegalArgumentException.class, () -> fit(new double[3][6], paired(), TWO));
        assertThrows(IllegalArgumentException.class, () -> fit(panel(), null, TWO));
        assertThrows(IllegalArgumentException.class, () -> fit(new double[][]{{0,0,2,2}}, null, TWO));
        assertThrows(IllegalArgumentException.class,
                () -> fit(panel(), paired(), new Settings(4,.125,-.125,.25,.25,10000)));
    }

    @Test void projectionHasItsOwnWorkBoundWhenRelativesOutnumberFittingSamples() {
        var kin = identity(13);
        for (int i = 0; i < 10; i++)
            for (int j = 0; j < i; j++) kin[i][j] = kin[j][i] = .25;
        double[][] small = panel(), calls = new double[7][13];
        for (int j = 0; j < 7; j++) System.arraycopy(small[j],2,calls[j],9,4);
        // Four fitting samples require 112 products. Nine projections require 126.
        var error = assertThrows(IllegalArgumentException.class,
                () -> fit(calls, kin, new Settings(2,.125,-.125,.25,.25,125)));
        assertTrue(error.getMessage().contains("projection exceeds"));
        var fit = fit(calls, kin, new Settings(2,.125,-.125,.25,.25,126));
        assertEquals(9, fit.partition().related().size());
        assertEquals(3, fit.trace());
    }

    @Test void rejectsInvalidSettingsAndChecksExactWorkBound() {
        assertThrows(IllegalArgumentException.class, () -> new Settings(0,.125,-.125,.25,.25,1));
        assertThrows(IllegalArgumentException.class, () -> new Settings(101,.125,-.125,.25,.25,1));
        assertThrows(IllegalArgumentException.class, () -> new Settings(2,.5,-.125,.25,.25,1));
        assertThrows(IllegalArgumentException.class, () -> new Settings(2,.125,.125,.25,.25,1));
        assertThrows(IllegalArgumentException.class, () -> new Settings(2,.125,-.125,NA,.25,1));
        assertThrows(IllegalArgumentException.class, () -> new Settings(2,.125,-.125,.25,1.1,1));
        assertThrows(IllegalArgumentException.class, () -> new Settings(2,.125,-.125,.25,.25,0));
        assertThrows(IllegalArgumentException.class, () -> fit(new double[1][1001], null, TWO));
        long products = 7L*4*4;
        assertThrows(IllegalArgumentException.class,
                () -> fit(panel(), paired(), new Settings(2,.125,-.125,.25,.25,products-1)));
        assertEquals(3.0, fit(panel(), paired(), new Settings(2,.125,-.125,.25,.25,products)).trace());
    }
}
