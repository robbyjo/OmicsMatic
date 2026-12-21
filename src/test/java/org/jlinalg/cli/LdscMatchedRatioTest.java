/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import org.junit.jupiter.api.Test;

class LdscMatchedRatioTest {
    private static final double EPS = 1e-14;
    private static final double[][] CONSTANT = {{2, 2}, {1, 1}, {1, 1}};

    @Test void pairedControlMeansReduceOrIncreaseUncertainty() throws IOException {
        // Centered observed deletes are (-1,0,1), paired control means (-1/4,0,1/4).
        // Var(X)=4/3, Var(Y)=1/12, Cov=+/-1/3. Independent variance would be 5/27.
        double[] full = {6, 2, 4};
        double[][] positive = {{5, 6, 7}, {1.5, 4, 1.5}, {4, 2, 5}};
        var a = LdscMatchedRatio.compute(full, positive);
        var b = LdscMatchedRatio.compute(full, new double[][]{{5, 6, 7}, {1.5, 4, 1.5}, {5, 2, 4}});
        assertEquals(6, a.observed());
        assertEquals(3, a.controlMean());
        assertEquals(2, a.fold());
        assertEquals(1, a.controlMcSe());
        assertEquals(Math.sqrt(4.0 / 3), a.observedSe(), EPS);
        assertEquals(Math.sqrt(1.0 / 12), a.controlSe(), EPS);
        assertEquals(1.0 / 3, a.covariance(), EPS);
        assertEquals(-1.0 / 3, b.covariance(), EPS);
        assertEquals(Math.sqrt(1.0 / 27), a.se(), EPS);
        assertEquals(Math.sqrt(1.0 / 3), b.se(), EPS);
        assertFalse(a.weakDenominator());
        assertArrayEquals(new double[]{5, 6, 7}, positive[0]);
        assertArrayEquals(new double[]{6, 2, 4}, full);
    }

    @Test void proportionalDeletesCancelEvenWhenDrawsDiffer() throws IOException {
        var r = LdscMatchedRatio.compute(new double[]{4, 1, 3},
                new double[][]{{2, 4, 6, 8}, {0, 1, 2, 3}, {2, 3, 4, 5}});
        assertTrue(r.controlSe() > 0);
        assertEquals(1, r.controlMcSe());
        assertEquals(0, r.se());
        assertEquals(2, r.lower95());
        assertEquals(2, r.upper95());
    }

    @Test void signedWeakDenominatorAllowsAZeroDeleteMean() throws IOException {
        var r = LdscMatchedRatio.compute(new double[]{4, -1, -3},
                new double[][]{{4, 4}, {-3, 1}, {-5, -1}});
        assertEquals(-2, r.controlMean());
        assertEquals(-2, r.fold());
        assertEquals(2, r.controlSe());
        assertEquals(2, r.se());
        assertEquals(-5.919927969080108, r.lower95(), EPS);
        assertEquals(1.919927969080108, r.upper95(), EPS);
        assertTrue(r.weakDenominator());
    }

    @Test void zeroObservedIsValidAndMcVariationIsSeparate() throws IOException {
        var r = LdscMatchedRatio.compute(new double[]{0, -2, 6},
                new double[][]{{-1, 1}, {2, 1}, {2, 3}});
        assertEquals(0, r.fold());
        assertEquals(4, r.controlMcSe());
        assertEquals(0, r.controlSe());
        assertEquals(.5, r.se(), EPS);
        assertFalse(r.weakDenominator());
    }

    @Test void tinySignedDenominatorAndLargeScalePreserveFiniteResults() throws IOException {
        for (double scale : new double[]{1e-200, 1e200}) {
            var r = LdscMatchedRatio.compute(new double[]{scale, -scale, -scale},
                    new double[][]{{0, 2 * scale}, {-scale, -scale}, {-scale, -scale}});
            assertEquals(-1, r.fold());
            assertEquals(scale, r.observedSe(), scale * EPS);
            assertEquals(1, r.se(), EPS);
            assertFalse(r.weakDenominator());
        }
    }

    @Test void compensatedControlMeansAndCenteredLargeOffsetsKeepSmallChanges() throws IOException {
        var r = LdscMatchedRatio.compute(new double[]{1, 1e16, 3, -1e16},
                new double[][]{{1e16, 1e16 + 2}, {1e16, 1e16}, {3, 3}, {-1e16, -1e16}});
        assertEquals(1, r.controlMean());
        assertEquals(1, r.observedSe());
        assertEquals(1, r.se());
    }

    @Test void invalidSizesAndUnpairedBlocksFail() {
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(null, CONSTANT));
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(new double[]{1, 2}, new double[][]{{1, 1}, {2, 2}}));
        double[] full = {1, 2, 3};
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(full, null));
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(full, new double[][]{{1, 1}, {2, 2}}));
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(full, new double[][]{{1}, {2}, {3}}));
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(full, new double[][]{{1, 1}, {2}, {3, 3}}));
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(full, new double[][]{{1, 1}, null, {3, 3}}));
    }

    @Test void invalidEstimatesAndUndefinedFoldFail() {
        for (double invalid : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY}) {
            assertThrows(IOException.class, () -> LdscMatchedRatio.compute(new double[]{1, 1, invalid}, CONSTANT));
            assertThrows(IOException.class, () -> LdscMatchedRatio.compute(new double[]{1, 1, 1},
                    new double[][]{{1, 1}, {1, invalid}, {1, 1}}));
        }
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(new double[]{0, -1, 1}, CONSTANT));
    }

    @Test void outOfRangeRatioCovarianceAndIntervalsFailInsteadOfClipping() {
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(new double[]{Double.MIN_VALUE, 4, 4}, CONSTANT));
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(new double[]{Double.MAX_VALUE, .5, .5}, CONSTANT));
        for (double scale : new double[]{1e-200, 1e200}) {
            assertThrows(IOException.class, () -> LdscMatchedRatio.compute(new double[]{1, 1, 1},
                    new double[][]{{0, scale}, {0, scale}, {0, scale}}));
        }
        assertThrows(IOException.class, () -> LdscMatchedRatio.compute(new double[]{1e308, 1, 1},
                new double[][]{{0, 1.6e308}, {1, 1}, {1, 1}}));
    }
}
