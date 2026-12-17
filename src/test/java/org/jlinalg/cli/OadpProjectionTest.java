/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class OadpProjectionTest {
    private static final double TOL = 2e-13;

    @Test
    void inSpanObservationPreservesCoordinatesAndReferenceScale() throws IOException {
        double[] d = {5, 3};
        double[] scores = {-3, 4};
        var result = OadpProjection.adjust(d, scores, 25);

        assertArrayEquals(new double[]{-3, 4}, result.coordinates(), TOL);
        assertEquals(1, result.rho(), TOL);
        assertEquals(9.0 / 25, result.conditionRatio(), TOL);
        assertArrayEquals(new double[]{5, 3}, d);
        assertArrayEquals(new double[]{-3, 4}, scores);
    }

    @Test
    void outOfSpanObservationMatchesAnalyticSolutionAcrossScales() throws IOException {
        // Before rescaling, Gram = [[9, 3], [3, 9]]. The leading eigenvalue
        // is 12 and both augmented scores are sqrt(6) up to a common sign.
        for (double scale : new double[]{1, 1e-150, 1e150}) {
            var result = OadpProjection.adjust(new double[]{3 * scale},
                    new double[]{scale}, 9 * scale * scale);
            assertEquals(3, result.coordinates()[0] / scale, TOL);
            assertEquals(3 / Math.sqrt(6), result.rho(), TOL);
            assertEquals(0.5, result.gap(), TOL);
            assertEquals(1, result.conditionRatio(), TOL);
        }
    }

    @Test
    void reversingOneReferenceAxisOnlyReversesItsProjectedCoordinate() throws IOException {
        double[] d = {5, 2};
        var a = OadpProjection.adjust(d, new double[]{0.6, -0.8}, 2);
        var b = OadpProjection.adjust(d, new double[]{-0.6, -0.8}, 2);
        assertTrue(a.coordinates()[0] > 0 && a.coordinates()[1] < 0);
        assertArrayEquals(new double[]{-a.coordinates()[0], a.coordinates()[1]}, b.coordinates(), TOL);
        assertEquals(a.rho(), b.rho(), TOL);
        assertEquals(a.gap(), b.gap(), TOL);
        assertEquals(a.conditionRatio(), b.conditionRatio(), TOL);
    }

    @Test
    void allowsTiesInsideTheRetainedSubspaceAndZeroObservation() throws IOException {
        var result = OadpProjection.adjust(new double[]{2, 2}, new double[]{0, 0}, 0);
        assertArrayEquals(new double[]{0, 0}, result.coordinates(), TOL);
        assertEquals(1, result.rho(), TOL);
        assertEquals(1, result.gap(), TOL);
        assertEquals(1, result.conditionRatio(), TOL);
    }

    @Test
    void rejectsIndistinguishableCutoffAndNonuniqueRotationSeparately() {
        double[] d = {3, 2};
        double[] zero = {0, 0};
        for (double norm2 : new double[]{4, Math.nextDown(4.0)}) {
            var tie = assertThrows(IOException.class, () -> OadpProjection.adjust(d, zero, norm2));
            assertTrue(tie.getMessage().contains("subspace"));
        }
        // The orthogonal row displaces the second axis, leaving no alignment for it.
        var lostAxis = assertThrows(IOException.class, () -> OadpProjection.adjust(d, zero, 5));
        assertTrue(lostAxis.getMessage().contains("Procrustes"));
    }

    @Test
    void rejectsMalformedSpectraScoresAndNorms() {
        for (double[] d : new double[][]{{}, {1, 2}, {1, 0}, {-1}, {Double.NaN}, {Double.POSITIVE_INFINITY}}) {
            assertThrows(IOException.class, () -> OadpProjection.adjust(d, new double[d.length], 0));
        }
        double[] d = {2};
        for (double[] scores : new double[][]{{}, {1, 0}, {Double.NaN}, {Double.NEGATIVE_INFINITY}, {1.1}}) {
            assertThrows(IOException.class, () -> OadpProjection.adjust(d, scores, 1));
        }
        for (double norm2 : new double[]{-1, Double.NaN, Double.POSITIVE_INFINITY}) {
            assertThrows(IOException.class, () -> OadpProjection.adjust(d, new double[]{0}, norm2));
        }
    }
}
