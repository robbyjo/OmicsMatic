/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

/**
 * Expected values from R 4.6.1 with the bundled limma 3.68.5 and statmod 1.5.2
 * source functions. Calls used squeezeVar(v, df, covariate=x, legacy=TRUE).
 */
final class LimmaTrendTest {
    @Test void twoColumnsPreserveTiesAndInputOrder() {
        double[] v = {4, .01, 6, 40}, x = {-1, 3, 0, 0};
        var fit = LimmaTrend.squeeze(v, 7, x);
        assertEquals(1.1026119664573171, fit.priorDegreesOfFreedom(), 1e-12);
        assertArrayEquals(new double[]{9.995579171162243, .007035202168265173,
            1.628077663733096, 1.628077663733096}, fit.priorVariances(), 1e-11);
        assertArrayEquals(new double[]{4.815884725485151, .009596547189853049,
            5.405064205919565, 34.77830841226406}, fit.posteriorVariances(), 1e-11);
        assertArrayEquals(new double[]{4, .01, 6, 40}, v);
        assertArrayEquals(new double[]{-1, 3, 0, 0}, x);
    }

    @Test void thirdColumnStartsAtSixFeaturesAndOffsetsOnlyThePriorFit() {
        var fit = LimmaTrend.squeeze(new double[]{3, 2, 7, 0, 1, 5}, 3, new double[]{2, 0, 1, 3, 9, 2});
        assertEquals(1, fit.offset());
        assertTrue(fit.warnings().get(0).contains("Zero sample variances"));
        assertEquals(.40138818032518819, fit.priorDegreesOfFreedom(), 1e-12);
        assertArrayEquals(new double[]{.003623698811933434, 1.201037282348818, .05061423783791454,
            .0006684011112850464, .02538576452231256, .003623698811933434}, fit.priorVariances(), 1e-12);
        assertEquals(7.887612103138103e-5, fit.posteriorVariances()[3], 1e-15);
    }

    private static double[] variances() {
        return IntStream.rangeClosed(1, 30).mapToDouble(i -> Math.pow(1 + (i * 7) % 13, 2)).toArray();
    }

    @Test void fourthColumnUsesTertilesAtThirtyFeatures() {
        double[] x = IntStream.rangeClosed(1, 30).mapToDouble(i -> (i * 11) % 31).toArray();
        var fit = LimmaTrend.squeeze(variances(), 7, x);
        assertTrue(fit.finite());
        assertTrue(fit.warnings().isEmpty());
        assertEquals(1.7047652609990041, fit.priorDegreesOfFreedom(), 1e-12);
        assertEquals(18.341739819312352, fit.priorVariances()[0], 1e-10);
        assertEquals(14.836946365172285, fit.priorVariances()[15], 1e-10);
        assertEquals(10.104119560839507, fit.posteriorVariances()[29], 1e-10);
    }

    @Test void repeatedInteriorKnotsArePermitted() {
        double[] x = new double[30];
        x[1] = 1;
        Arrays.fill(x, 2, 26, 2);
        System.arraycopy(new double[]{5, 6, 7, 9}, 0, x, 26, 4);
        var fit = LimmaTrend.squeeze(variances(), 7, x);
        assertEquals(1.7267719089137712, fit.priorDegreesOfFreedom(), 1e-12);
        assertEquals(18.646621433052857, fit.priorVariances()[4], 1e-10);
        assertEquals(8.307884275153896, fit.posteriorVariances()[29], 1e-10);
    }

    @Test void equalBoundaryKnotsMoveInwardInSequenceAndWarn() {
        double[] x = new double[30];
        for (int i = 13; i < 17; i++) x[i] = i - 12;
        Arrays.fill(x, 17, 30, 5);
        var fit = LimmaTrend.squeeze(variances(), 7, x);
        assertTrue(fit.warnings().get(0).contains("boundary knots"));
        assertEquals(1.7091852726057177, fit.priorDegreesOfFreedom(), 1e-12);
        assertEquals(10.084599335570491, fit.priorVariances()[15], 1e-10);
        assertEquals(10.868649115388768, fit.posteriorVariances()[29], 1e-10);
    }

    @Test void splineDimensionIsCappedByDistinctIntensities() {
        var fit = LimmaTrend.squeeze(new double[]{3, 2, 7, 1, 1, 5}, 7, new double[]{1, 0, 0, 1, 0, 0});
        assertEquals(5.851293539694424, fit.priorDegreesOfFreedom(), 1e-11);
        assertEquals(1.679308803077933, fit.priorVariances()[0], 1e-12);
        assertEquals(2.804428985991407, fit.priorVariances()[1], 1e-12);
    }

    @Test void infinitePriorDfUsesFittedTrendUnlessCovariateIsConstant() {
        double[] v = {1, 2, 4};
        var fit = LimmaTrend.squeeze(v, 7, new double[]{1, 2, 3});
        assertEquals(Double.POSITIVE_INFINITY, fit.priorDegreesOfFreedom());
        assertArrayEquals(new double[]{1.161376950961572, 2.322753901923143, 4.645507803846288},
            fit.priorVariances(), 1e-12);
        assertArrayEquals(fit.priorVariances(), fit.posteriorVariances());
        var flat = LimmaTrend.squeeze(new double[]{1, 1, 1}, 7, new double[]{-0.0, 0, 0});
        assertArrayEquals(new double[]{1, 1, 1}, flat.priorVariances());
        assertEquals(Double.POSITIVE_INFINITY, flat.priorDegreesOfFreedom());
    }

    @Test void zeroMedianIsReported() {
        var fit = LimmaTrend.squeeze(new double[]{0, 0, 1}, 7, new double[]{1, 2, 3});
        assertTrue(fit.warnings().get(0).contains("unreliable"));
        assertEquals(2, fit.offset());
        assertEquals(.441473417545016, fit.priorDegreesOfFreedom(), 1e-12);
        assertEquals(3.7956220264413494e-9, fit.posteriorVariances()[0], 1e-19);
    }

    @Test void rejectsInvalidShapesNonfiniteValuesAndDegenerateKnots() {
        double[] x = {1, 2, 3};
        assertThrows(IllegalArgumentException.class, () -> LimmaTrend.squeeze(x, 3, new double[2]));
        assertThrows(IllegalArgumentException.class, () -> LimmaTrend.squeeze(new double[2], 3, new double[2]));
        assertThrows(IllegalArgumentException.class, () -> LimmaTrend.squeeze(x, 0, x));
        assertThrows(IllegalArgumentException.class, () -> LimmaTrend.squeeze(x, Double.POSITIVE_INFINITY, x));
        assertThrows(IllegalArgumentException.class, () -> LimmaTrend.squeeze(new double[]{1, 2, -1}, 3, x));
        assertThrows(IllegalArgumentException.class, () -> LimmaTrend.squeeze(x, 3, new double[]{1, 2, Double.NaN}));
        assertThrows(IllegalArgumentException.class, () ->
            LimmaTrend.squeeze(new double[]{1, 2, 3, 4, 5, 6}, 7, new double[]{0, 0, 0, 0, 1, 3}));
    }
}
