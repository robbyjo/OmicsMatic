/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.MaxLfqProfile.fit;
import static org.junit.jupiter.api.Assertions.*;

class MaxLfqProfileTest {
    private static final double EPS = 1e-11;

    @Test void oddMedianResistsOutlierAndConservesRawSum() throws IOException {
        List<double[]> data = List.of(new double[]{1, 1}, new double[]{2, 1}, new double[]{1e8, 1});
        var result = fit(data, new double[]{7, 8}, 2, false);
        assertArrayEquals(new double[]{10, 5}, result.intensities(), EPS);
        assertArrayEquals(new int[]{1, 1}, result.component());
        assertEquals(0, result.residual(), EPS);
        assertEquals(1, result.edges().size());
        var edge = result.edges().get(0);
        assertEquals(0, edge.left());
        assertEquals(1, edge.right());
        assertEquals(3, edge.shared());
        assertEquals(1, edge.medianLog2(), EPS);
        assertEquals(0, edge.weight());
        assertEquals(1, edge.log2Ratio(), EPS);
    }

    @Test void evenMedianUsesMiddleLogsAndReversesWithSampleOrder() throws IOException {
        var a = fit(List.of(new double[]{4, 1}, new double[]{1, 4}), new double[]{7, 1}, 2, false);
        assertEquals(0, a.edges().get(0).medianLog2(), EPS);
        assertArrayEquals(new double[]{4, 4}, a.intensities(), EPS);
        var b = fit(List.of(new double[]{1, 1}, new double[]{16, 1}), new double[]{5, 5}, 2, false);
        var c = fit(List.of(new double[]{1, 1}, new double[]{1, 16}), new double[]{5, 5}, 2, false);
        assertArrayEquals(new double[]{8, 2}, b.intensities(), EPS);
        assertArrayEquals(new double[]{2, 8}, c.intensities(), EPS);
        assertEquals(-b.edges().get(0).log2Ratio(), c.edges().get(0).log2Ratio(), EPS);
    }

    @Test void tiedRatiosAndSparseSamples() throws IOException {
        var data = List.of(new double[]{3, 3, 0}, new double[]{5, 5, 0}, new double[]{0, 7, 4});
        var fit = fit(data, new double[]{8, 16, 4}, 2, false);
        assertArrayEquals(new int[]{1, 1, 0}, fit.component());
        assertArrayEquals(new double[]{12, 12, 0}, fit.intensities(), EPS);
        assertEquals(1, fit.edges().size());
        assertEquals(0, fit.edges().get(0).log2Ratio(), EPS);
    }

    @Test void missingEdgesNeverBecomeRatiosByStabilization() throws IOException {
        var data = List.of(new double[]{1, 1, 0}, new double[]{3, 0, 2}, new double[]{0, 8, 1});
        var fit = fit(data, new double[]{4, 9, 3}, 2, true);
        assertTrue(fit.edges().isEmpty());
        assertArrayEquals(new int[3], fit.component());
        assertArrayEquals(new double[3], fit.intensities());
        assertEquals(0, fit.residual());
        assertArrayEquals(new double[2], fit(List.of(), new double[2], 1, true).intensities());
        assertArrayEquals(new int[1], fit(List.of(new double[]{9}), new double[]{9}, 1, true).component());
    }

    @Test void disjointComponentsUseOnlyTheirOwnSignalAndFirstAppearance() throws IOException {
        var data = List.of(new double[]{0, 0, 3, 0, 1, 0}, new double[]{1, 0, 0, 4, 0, 0},
                new double[]{0, 2, 0, 0, 0, 0}, new double[]{0, 0, 0, 0, 0, 0});
        var fit = fit(data, new double[]{10, 1000, 60, 15, 20, 0}, 1, false);
        assertArrayEquals(new int[]{1, 0, 2, 1, 2, 0}, fit.component());
        assertArrayEquals(new double[]{5, 0, 60, 20, 20, 0}, fit.intensities(), EPS);
        assertEquals(2, fit.edges().size());
        assertEquals(0, fit.edges().get(0).left());
        assertEquals(2, fit.edges().get(1).left());
    }

    @Test void pairwiseMsmsMaskAdmitsEitherDirectSideAndDropsTwoMatches() throws IOException {
        var data = List.of(new double[]{4, 2, 3}, new double[]{1, 2, 5});
        var direct = List.of(new boolean[]{true, false, false}, new boolean[]{false, true, false});
        var fit = fit(data, new double[]{5, 4, 8}, 2, false, direct);
        assertEquals(1, fit.edges().size());
        assertEquals(2, fit.edges().get(0).shared());
        assertArrayEquals(new double[]{4.5, 4.5, 0}, fit.intensities(), EPS);
        assertEquals(3, fit(data, new double[]{5, 4, 8}, 2, false, null).edges().size());
        assertEquals(3, fit(data, new double[]{5, 4, 8}, 1, false, direct).edges().size());
        assertArrayEquals(new double[]{1, 2, 5}, data.get(1));
        assertArrayEquals(new boolean[]{false, true, false}, direct.get(1));
    }

    @Test void stabilizeIntermediateUsesAllNormalizedValuesAndGeometricInterpolation() throws IOException {
        // Two shared features out of eight. Median log2 ratio = 1.5, log2(48/3) = 4, w = .6.
        var data = List.of(new double[]{2, 1}, new double[]{8, 2}, new double[]{23, 0},
                new double[]{3, 0}, new double[]{3, 0}, new double[]{3, 0}, new double[]{3, 0}, new double[]{3, 0});
        var fit = fit(data, new double[]{6, 3}, 2, true);
        assertEquals(0.6, fit.edges().get(0).weight(), EPS);
        assertEquals(1.5, fit.edges().get(0).medianLog2(), EPS);
        assertEquals(3, fit.edges().get(0).log2Ratio(), EPS);
        assertArrayEquals(new double[]{8, 1}, fit.intensities(), EPS);
        assertEquals(1.5, fit(data, new double[]{6, 3}, 2, false).edges().get(0).log2Ratio(), EPS);
    }

    @Test void stabilizationBoundariesAndLeftRightSymmetry() throws IOException {
        for (int n : new int[]{4, 5, 10, 11}) {
            double[][] rows = new double[n][2];
            for (int j = 0; j < n; j++) rows[j] = new double[]{j < 2 ? 1 : 0, 1};
            var fit = fit(Arrays.asList(rows), new double[]{2, n}, 2, true);
            assertEquals(n <= 5 ? 0 : 1, fit.edges().get(0).weight());
            assertEquals(n <= 5 ? 1 + n / 2.0 : 2, fit.intensities()[0], EPS);
        }
    }

    @Test void inconsistentCycleGetsOneVotePerPairRegardlessOfCount() throws IOException {
        var data = List.of(new double[]{2, 1, 0}, new double[]{2, 1, 0}, new double[]{2, 1, 0},
                new double[]{0, 2, 1}, new double[]{1, 0, 1});
        var fit = fit(data, new double[]{7, 5, 2}, 1, false);
        double[] v = fit.intensities();
        assertEquals(3, fit.edges().get(0).shared());
        assertEquals(Math.cbrt(2), v[0] / v[1], EPS);
        assertEquals(Math.cbrt(2), v[1] / v[2], EPS);
        assertEquals(14, v[0] + v[1] + v[2], EPS);
        assertEquals(2.0 / 3, fit.residual(), EPS);
    }

    @Test void incompleteGraphWithBridgeUsesJointLeastSquares() throws IOException {
        var data = List.of(new double[]{2, 1, 0, 0}, new double[]{0, 2, 1, 0},
                new double[]{1, 0, 1, 0}, new double[]{0, 0, 2, 1});
        var fit = fit(data, new double[]{3, 3, 4, 1}, 1, false);
        double[] v = fit.intensities();
        assertArrayEquals(new int[]{1, 1, 1, 1}, fit.component());
        assertEquals(Math.cbrt(2), v[0] / v[1], EPS);
        assertEquals(Math.cbrt(2), v[1] / v[2], EPS);
        assertEquals(2, v[2] / v[3], EPS);
        assertEquals(11, Arrays.stream(v).sum(), EPS);
        assertEquals(Math.sqrt(1.0 / 3), fit.residual(), EPS);
    }

    @Test void hugeRatiosAndSumsAllowRepresentableAnswers() throws IOException {
        var data = List.of(new double[]{1e250, 1e-250});
        double[] v = fit(data, new double[]{1e250, 1e-250}, 1, true).intensities();
        assertEquals(1, v[0] / 1e250, EPS);
        assertEquals(1, v[1] / 1e-250, EPS);
        double max = Double.MAX_VALUE;
        var symmetric = List.of(new double[]{max, max}, new double[]{max, max});
        assertArrayEquals(new double[]{max, max}, fit(symmetric, new double[]{max, max}, 1, true).intensities());
    }

    @Test void rejectsUnrepresentableIntensities() {
        double max = Double.MAX_VALUE, min = Double.MIN_VALUE;
        assertThrows(IOException.class, () -> fit(List.of(new double[]{4, 1}), new double[]{max, max}, 1, false));
        assertThrows(IOException.class, () -> fit(List.of(new double[]{max, min}), new double[]{1, 1}, 1, false));
    }

    @Test void rejectsInvalidMeasurementsAndFlags() {
        double[] totals = {1, 2};
        var data = List.of(new double[]{1, 2});
        for (double bad : new double[]{-1, Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
            assertThrows(IOException.class, () -> fit(List.of(new double[]{bad, 2}), totals, 1, true));
            assertThrows(IOException.class, () -> fit(data, new double[]{1, bad}, 1, false));
        }
        assertThrows(IOException.class, () -> fit(data, totals, 0, false));
        assertThrows(IOException.class, () -> fit(data, new double[]{1, 0}, 1, true));
        assertThrows(IOException.class, () -> fit(List.of(new double[]{0, 2}), totals, 1, false));
        assertThrows(IOException.class, () -> fit(data, new double[1], 1, false));
        assertThrows(IOException.class, () -> fit(data, totals, 1, true, List.of()));
        assertThrows(IOException.class, () -> fit(data, totals, 1, true, List.of(new boolean[1])));
    }
}
