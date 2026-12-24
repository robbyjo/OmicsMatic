/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class LimmaLinearFitTest {
    private static final double EPS = 1e-12;

    @Test void ordinaryFitIncludesTheInterceptOnlyIfSupplied() {
        double[][] x = {{1,0},{1,0},{1,0},{1,1},{1,1},{1,1}};
        double[][] y = {{1,2,3,2,4,6},{0,0,0,0,0,0}};
        var r = LimmaLinearFit.fit(y, x, null, null);
        assertArrayEquals(new double[]{2,2}, r.coefficients()[0], EPS);
        assertArrayEquals(new double[]{Math.sqrt(1.0 / 3),Math.sqrt(2.0 / 3)}, r.unscaled()[0], EPS);
        assertArrayEquals(new double[]{2.5,0}, r.variances(), EPS);
        assertArrayEquals(new double[]{3,0}, r.averages(), EPS);
        assertEquals(4, r.residualDf());
        assertEquals(-Math.sqrt(.5), r.correlation()[0][1], EPS);
        assertNotSame(r.unscaled()[0], r.unscaled()[1]);
        assertArrayEquals(new double[]{1,2,3,2,4,6}, y[0]);
        var slope = LimmaLinearFit.fit(new double[][]{{1,2,5}}, new double[][]{{0},{1},{2}}, null, null);
        assertEquals(2.4, slope.coefficients()[0][0], EPS);
        assertEquals(.6, slope.variances()[0], EPS);
        assertEquals(1, slope.correlation()[0][0]);
    }

    @Test void ordinaryContrastsCanDropAnUnusedCoefficient() {
        double[][] x = {{1,0,0},{1,0,0},{0,1,0},{0,1,0},{0,0,1},{0,0,1}};
        var r = LimmaLinearFit.fit(new double[][]{{3,5,1,3,6,8}}, x, null,
            new double[][]{{0},{-1},{1}});
        assertEquals(5, r.coefficients()[0][0], EPS);
        assertEquals(1, r.unscaled()[0][0], EPS);
        assertEquals(2, r.variances()[0], EPS);
        assertEquals(3, r.residualDf());
    }

    @Test void precisionWeightsUseCommonCorrelationForNonorthogonalContrasts() {
        double[][] x = {{1,0,1},{1,0,0},{1,1,0},{1,1,1},{1,2,0},{1,2,0}};
        double[][] y = {{1,3,4,9,2,5},{6,7,3,2,8,2}};
        double[][] w = {{1,2,3,2,4,1},{.5,1,.5,1,1,3}};
        double[][] c = {{-1,0},{1,2},{0,1}};
        // R lm.wfit, V = chol2inv(qr(X)$qr) and D the diagonal matrix of
        // marginal standard errors. Contrast variance is diag(t(C) D cov2cor(V) D C).
        var m = LimmaLinearFit.fit(y, x, w, null);
        assertArrayEquals(new double[]{.591399775601311,.384425872219245,.701862406343596},
            m.unscaled()[0], EPS);
        assertArrayEquals(new double[]{.909872986992699,.520088264892305,1.028288407588225},
            m.unscaled()[1], EPS);
        var r = LimmaLinearFit.fit(y, x, w, c);
        assertArrayEquals(new double[]{-2.068965517241381,4.413793103448276}, r.coefficients()[0], EPS);
        assertArrayEquals(new double[]{-8.639344262295079,-5.901639344262295}, r.coefficients()[1], EPS);
        assertArrayEquals(new double[]{.930777273124644,1.245421822629201}, r.unscaled()[0], EPS);
        assertArrayEquals(new double[]{1.366021800080565,1.750898713520686}, r.unscaled()[1], EPS);
        assertArrayEquals(new double[]{17.402298850574713,10.327868852459018}, r.variances(), EPS);
        assertArrayEquals(new double[]{4,28.0 / 6}, r.averages(), EPS);
        assertEquals(3, r.residualDf());
        assertEquals(.913259302274819, r.correlation()[0][1], EPS);
        assertEquals(r.correlation()[1][0], r.correlation()[0][1]);
        assertArrayEquals(new double[]{1,0,1}, x[0]);
        assertArrayEquals(new double[]{1,2,3,2,4,1}, w[0]);
        assertArrayEquals(new double[]{1,3,4,9,2,5}, y[0]);
    }

    @Test void orthogonalDesignUsesMarginalErrorsEvenWithUnequalWeights() {
        double[][] x = {{1,-1},{1,-1},{1,1},{1,1}};
        var r = LimmaLinearFit.fit(new double[][]{{1,3,2,4}}, x, new double[][]{{1,1,1,3}},
            new double[][]{{1,1},{1,-1}});
        assertArrayEquals(new double[]{3.5,2}, r.coefficients()[0], EPS);
        assertArrayEquals(new double[]{Math.sqrt(.375),Math.sqrt(.375)}, r.unscaled()[0], EPS);
        assertEquals(0, r.correlation()[0][1], EPS);
        assertEquals(2.5, r.variances()[0], EPS);
    }

    @Test void inverseRPreservesTheScaleOfEachDesignColumn() {
        double[][] x = {{1e50,0},{1e50,0},{0,1e-50},{0,1e-50}};
        var r = LimmaLinearFit.fit(new double[][]{{1,3,6,10}}, x, null,
            new double[][]{{-1e50},{1e-50}});
        assertEquals(6, r.coefficients()[0][0], EPS);
        assertEquals(1, r.unscaled()[0][0], EPS);
        assertEquals(5, r.variances()[0], EPS);
        ExpressionQr singular = new ExpressionQr(new double[][]{{1,1},{2,2}}, false);
        assertThrows(IllegalArgumentException.class, singular::inverseR);
    }

    @Test void requireFullRankIndependentTestsAndPositiveResidualDf() {
        double[][] y = {{1,2,3}};
        double[][] x = {{1,0},{1,0},{1,1}};
        reject(y, new double[][]{{1,1},{1,1},{1,1}}, null, null);
        reject(y, new double[][]{{1,1},{1,1},{1,1+1e-9}}, null, null);
        reject(y, new double[][]{{1,0,0},{0,1,0},{0,0,1}}, null, null);
        reject(y, x, null, new double[][]{{1,2},{-1,-2}});
        reject(y, x, null, new double[][]{{0},{0}});
        reject(y, x, null, new double[][]{{1}});
        reject(y, x, null, new double[][]{{1,2,3},{2,1,0}});
        reject(y, x, new double[][]{{1e-30,1e-30,1}}, null);
    }

    @Test void noImplicitOmissionRecyclingOrFiniteValueRepair() {
        double[][] y = {{1,2,3}};
        double[][] x = {{1},{1},{1}};
        reject(y, new double[][]{{1},{1}}, null, null);
        reject(y, new double[][]{{1},{1},null}, null, null);
        reject(y, x, new double[][]{{1}}, null);
        reject(y, x, new double[][]{{1,0,1}}, null);
        reject(y, x, new double[][]{{1,-1,1}}, null);
        reject(y, x, new double[][]{{1,Double.POSITIVE_INFINITY,1}}, null);
        reject(y, x, null, new double[][]{{Double.NaN}});
        reject(new double[][]{{1,Double.NaN,3}}, x, null, null);
        reject(new double[][]{{1,Double.MAX_VALUE,3}}, x, new double[][]{{1,4,1}}, null);
        reject(new double[][]{{1,2,3},{1,2}}, x, null, null);
        reject(new double[0][], x, null, null);
    }

    private static void reject(double[][] y, double[][] x, double[][] weights, double[][] contrasts) {
        assertThrows(IllegalArgumentException.class, () -> LimmaLinearFit.fit(y, x, weights, contrasts));
    }
}
