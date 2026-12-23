/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Arrays;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class Deseq2PcaTest {
    private static final double TOL = 1e-12;

    @Test void stableCutoffAndUnscaledScoresUseTheEntireSpectrum() {
        // The three selected centered rows are orthogonal with lengths 6, 4 and 2.
        double[][] genes = {
                {1,-1,-1,1}, {103,103,97,97}, {-1,1,1,-1}, {-2,2,-2,2}, {.1,.1,.1,.1}
        };
        var result = Deseq2Pca.fit(genes, 3, 2);
        assertArrayEquals(new int[]{1,3,0}, result.selected());
        assertArrayEquals(new double[]{4./3,12,4./3,16./3,0}, result.variances(), TOL);
        var pca = result.pca();
        assertArrayEquals(new double[]{100,0,0}, pca.means(), TOL);
        assertArrayEquals(new double[]{6,4}, pca.singularValues(), TOL);
        assertArrayEquals(new double[]{12,16./3}, pca.explainedVariance(), TOL);
        assertArrayEquals(new double[]{36./56,16./56}, pca.explainedVarianceRatio(), TOL);
        assertEquals(4./3, pca.noiseVariance(), TOL);
        assertFalse(pca.nonUniqueAxes());
        assertFalse(pca.zeroTotalVariance());
        assertEquals(4, pca.scores().length);
        for (int s = 0; s < 4; s++) {
            assertArrayEquals(new double[]{s < 2 ? 3 : -3, s % 2 == 0 ? -2 : 2}, pca.scores()[s], TOL);
        }
        assertArrayEquals(new double[]{103,103,97,97}, genes[1]);
    }

    @Test void refinedRowMeanCanChangeTheSelectedFeature() {
        // Ordinary summation rounds the first mean down to 1, doubling its variance.
        double u = Math.ulp(1.0);
        double[][] genes = {{1,1+u,1+u}, {-u,0,u}};
        var fit = Deseq2Pca.fit(genes, 1, 1);
        assertArrayEquals(new double[]{u*u/2,u*u}, fit.variances());
        assertArrayEquals(new int[]{1}, fit.selected());
        assertArrayEquals(new double[]{1}, fit.pca().explainedVarianceRatio(), TOL);
    }

    @Test void largeNtopKeepsTiesAndWarnsForRepeatedAxes() {
        var result = Deseq2Pca.fit(new double[][]{{-1,1,0,0},{0,0,-1,1}}, Integer.MAX_VALUE, 2);
        assertArrayEquals(new int[]{0,1}, result.selected());
        assertTrue(result.pca().nonUniqueAxes());
        assertFalse(result.pca().zeroTotalVariance());
        assertArrayEquals(new double[]{.5,.5}, result.pca().explainedVarianceRatio(), TOL);
    }

    @Test void constantDecimalsKeepZeroScoresAndUndefinedFractions() {
        var result = Deseq2Pca.fit(new double[][]{{.1,.1,.1},{-.7,-.7,-.7}}, 500, 2);
        assertArrayEquals(new double[]{0,0}, result.variances());
        var pca = result.pca();
        assertTrue(pca.zeroTotalVariance());
        assertTrue(pca.nonUniqueAxes());
        assertArrayEquals(new double[]{.1,-.7}, pca.means());
        for (double fraction : pca.explainedVarianceRatio()) assertTrue(Double.isNaN(fraction));
        for (double[] scores : pca.scores()) assertArrayEquals(new double[]{0,0}, scores, 0);
    }

    @Test void malformedAndUnselectedInvalidRowsFailBeforePca() {
        double[][] genes = {{1,2},{0,1}};
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(null, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(new double[0][], 1, 1));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(new double[][]{{1}}, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(genes, 0, 1));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(genes, 1, 0));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(genes, 1, 2));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(genes, 500, 3));
        for (double[] bad : new double[][]{null,{1},{0,Double.NaN},{0,Double.POSITIVE_INFINITY},{1e200,-1e200}}) {
            assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(new double[][]{{0,1},bad}, 1, 1));
        }
    }

    @Test void twoReportedAxesStillRequireBoundedFullSvdWork() {
        double[][] genes = new double[1000][];
        Arrays.fill(genes, new double[1000]);
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(genes, 1000, 2));
        Arrays.fill(genes, new double[3000]);
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(genes, 1000, 2));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Pca.fit(new double[1][8193], 1, 1));
    }
}
