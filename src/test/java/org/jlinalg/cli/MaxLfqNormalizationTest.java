/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.List;

import org.junit.jupiter.api.Test;

import static org.jlinalg.cli.MaxLfqNormalization.fit;
import static org.junit.jupiter.api.Assertions.*;

class MaxLfqNormalizationTest {
    private static final double LN2 = Math.log(2);

    @Test void completeRowsUseEveryPairInOneSolve() throws IOException {
        var data = List.of(new double[]{1, 2, 4}, new double[]{3, 6, 12});
        var result = fit(data, new int[]{0, 1, 2});
        assertEquals(6L, result.ratios());
        assertEquals(1, result.iterations());
        assertEquals(12 * LN2 * LN2, result.initialObjective(), 1e-12);
        assertEquals(0, result.objective(), 1e-24);
        assertArrayEquals(new double[]{2, 1, 0.5}, result.factors(), 1e-12);
        assertArrayEquals(new double[]{3, 6, 12}, data.get(1), 0);
    }

    @Test void partialOverlapUsesObservedRatiosOnly() throws IOException {
        var result = fit(List.of(new double[]{1, 2, 0}, new double[]{1, 8, 0},
                new double[]{0, 1, 4}, new double[]{0, 0, 0}, new double[]{0, 1e100, 0}),
                new int[]{1, 0, 2});
        // First pair has geometric ratio 4, second pair has just one observation.
        assertArrayEquals(new double[]{4, 1, 0.25}, result.factors(), 1e-12);
        assertEquals(3, result.ratios());
        assertEquals(14 * LN2 * LN2, result.initialObjective(), 1e-12);
        assertEquals(2 * LN2 * LN2, result.objective(), 1e-12);
    }

    @Test void normalizationWeightsSpeciesInsteadOfPairMedians() throws IOException {
        var result = fit(List.of(new double[]{1, 1, 1}, new double[]{1, 4, 0},
                new double[]{1, 4, 0}), new int[]{0, 1, 2});
        // In log2 units x_A = -x_B = t, x_C = 0. Minimize 6t^2 + 2(2t-2)^2.
        assertArrayEquals(new double[]{Math.pow(2, 4.0 / 7), Math.pow(2, -4.0 / 7), 1},
                result.factors(), 1e-12);
        assertEquals(5, result.ratios());
    }

    @Test void summedFractionsDetermineRunSpecificFactors() throws IOException {
        // A and B each occupy two runs. Each ion spans both fractions, in different proportions.
        var rows = List.of(new double[]{2, 2, 4, 1}, new double[]{4, 1, 3, 1},
                new double[]{8, 1, 1, 5}, new double[]{2, 1, 2, 1});
        var result = fit(rows, new int[]{0, 0, 1, 1});
        assertTrue(result.iterations() > 0);
        assertEquals(4, result.ratios());
        assertArrayEquals(new double[]{0.5, 2, 1, 1}, result.factors(), 1e-7);
        double initial = 0, objective = 0;
        double[] f = result.factors();
        for (double[] row : rows) {
            initial += Math.pow(Math.log((row[0] + row[1]) / (row[2] + row[3])), 2);
            objective += Math.pow(Math.log((f[0] * row[0] + f[1] * row[1])
                    / (f[2] * row[2] + f[3] * row[3])), 2);
        }
        assertEquals(initial, result.initialObjective(), 1e-12);
        assertEquals(objective, result.objective(), 1e-16);
        assertTrue(result.objective() < 1e-14);
    }

    @Test void noisyFractionsConvergeAtNonzeroResidual() throws IOException {
        // Multiplying the second sample by 2 and 1/2 in paired rows adds a constant to the loss.
        var rows = new java.util.ArrayList<double[]>();
        for (double[] row : List.of(new double[]{2, 2, 4, 1}, new double[]{4, 1, 3, 1},
                new double[]{8, 1, 1, 5}, new double[]{2, 1, 2, 1})) {
            for (double multiplier : new double[]{2, 0.5})
                rows.add(new double[]{row[0], row[1], multiplier * row[2], multiplier * row[3]});
        }
        var result = fit(rows, new int[]{0, 0, 1, 1});
        assertArrayEquals(new double[]{0.5, 2, 1, 1}, result.factors(), 5e-6);
        assertEquals(8 * LN2 * LN2, result.objective(), 1e-12);
    }

    @Test void unevenRunCountsAndMissingFractions() throws IOException {
        var result = fit(List.of(new double[]{2, 1, 0}, new double[]{0, 2, 1},
                new double[]{2, 3, 1}, new double[]{0, 0, 100}), new int[]{1, 0, 1});
        assertEquals(3, result.ratios());
        assertArrayEquals(new double[]{0.5, 1, 2}, result.factors(), 1e-8);
    }

    @Test void extremeDynamicRangeAvoidsExplicitRatios() throws IOException {
        var result = fit(List.of(new double[]{1e300, 1e-300}), new int[]{0, 1});
        assertTrue(Double.isFinite(result.initialObjective()));
        assertEquals(1, result.factors()[0] * 1e300, 1e-11);
        assertEquals(1, result.factors()[1] * 1e-300, 1e-11);
        assertTrue(result.objective() < 1e-20);
        assertThrows(IOException.class, () -> fit(List.of(new double[]{Double.MAX_VALUE, Double.MIN_VALUE}),
                new int[]{0, 1}));
    }

    @Test void disconnectedSamplesFailEvenWithManyRatios() {
        var rows = List.of(new double[]{1, 2, 0, 0}, new double[]{0, 0, 1, 2},
                new double[]{3, 4, 0, 0}, new double[]{0, 0, 4, 5});
        var error = assertThrows(IOException.class, () -> fit(rows, new int[]{0, 1, 2, 3}));
        assertTrue(error.getMessage().contains("--normalization none"));
        assertThrows(IOException.class, () -> fit(List.of(new double[]{1, 0}), new int[]{0, 1}));
    }

    @Test void zeroResidualDoesNotProveIdentifiabilityOfFractions() {
        // Runs 0 and 1 are proportional. Damping must not mask their missing degree of freedom.
        var rows = List.of(new double[]{1, 2, 3}, new double[]{2, 4, 6}, new double[]{4, 8, 12});
        var error = assertThrows(IOException.class, () -> fit(rows, new int[]{0, 0, 1}));
        assertTrue(error.getMessage().contains("underidentified"));
    }

    @Test void malformedDesignsAndSignalsAreRejected() {
        var rows = List.of(new double[]{1, 1});
        assertThrows(IOException.class, () -> fit(null, new int[]{0, 1}));
        assertThrows(IOException.class, () -> fit(rows, null));
        assertThrows(IOException.class, () -> fit(List.of(), new int[]{0, 1}));
        assertThrows(IOException.class, () -> fit(rows, new int[]{0, 0}));
        assertThrows(IOException.class, () -> fit(rows, new int[]{0, -1}));
        assertThrows(IOException.class, () -> fit(rows, new int[]{1, 2}));
        assertThrows(IOException.class, () -> fit(rows, new int[]{0, 0, 2}));
        assertThrows(IOException.class, () -> fit(rows, new int[]{0, 1, 2}));
        for (double bad : new double[]{-1, Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY})
            assertThrows(IOException.class, () -> fit(List.of(new double[]{1, bad}), new int[]{0, 1}));
    }
}
