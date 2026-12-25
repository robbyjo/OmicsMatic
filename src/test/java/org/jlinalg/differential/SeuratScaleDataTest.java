/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.differential.SeuratScaleData.Options;

class SeuratScaleDataTest {
    @Test void reusesOneDesignWithOrderedAliasesAndAnIntercept() {
        double[][] x = {{1,2,0},{2,4,1},{3,6,0},{4,8,1},{5,10,0},{6,12,1}};
        var fit = new SeuratScaleData(x, Options.defaults(), false);
        x[0][0] = 99;
        assertEquals(3, fit.rank());
        assertEquals(4, fit.terms());
        double[] e = {1,-2,-2,4,1,-2};
        for (int k = 1; k < 6; k++) {
            double[] y = new double[6];
            for (int i = 0; i < y.length; i++) y[i] = k + 5 * (i + 1) - 4 * (i % 2) + k * e[i];
            double[] source = y.clone();
            var r = fit.apply(y);
            assertArrayEquals(source,y);
            assertArrayEquals(new double[]{k,5,Double.NaN,-4}, r.coefficients(), 1e-12);
            for (int i = 0; i < y.length; i++) {
                assertEquals(k * e[i],r.residuals()[i],1e-12);
                assertEquals(e[i] / Math.sqrt(6),r.scaled()[i],1e-12);
            }
            assertEquals(k * Math.sqrt(6),r.divisor(),1e-12);
            assertFalse(r.nearPerfect());
        }
    }

    @Test void noCenterUsesUnadjustedSumsOfSquares() {
        for (boolean split : new boolean[]{false,true}) {
            var fit = new SeuratScaleData(new double[3][0],new Options(false,true,0.5,false),split);
            var r = fit.apply(new double[]{-3,0,4});
            assertEquals(0, r.center());
            assertEquals(Math.sqrt(12.5),r.divisor());
            assertArrayEquals(new double[]{-3 / Math.sqrt(12.5),0,0.5},r.scaled(),1e-15);
            assertEquals(1,r.clipped());
        }
    }

    @Test void warnsOnNumericallyPerfectFitAndHandlesZeroGenes() {
        var fit = new SeuratScaleData(new double[][]{{1},{2},{3},{4}},Options.defaults(),false);
        assertTrue(fit.apply(new double[]{5,7,9,11}).nearPerfect());
        var zero = fit.apply(new double[4]);
        assertEquals(0,zero.divisor());
        assertArrayEquals(new double[4],zero.scaled());
        assertFalse(zero.nearPerfect());
    }

    @Test void refusesUndefinedInputs() {
        assertThrows(IllegalArgumentException.class, () -> new Options(true,true,Double.NaN,false));
        assertThrows(IllegalArgumentException.class, () -> new SeuratScaleData(new double[1][0], Options.defaults(),false));
        assertThrows(IllegalArgumentException.class, () -> new SeuratScaleData(new double[][]{{0},{1}}, Options.defaults(),false));
        var fit = new SeuratScaleData(new double[3][0], Options.defaults(),false);
        assertThrows(IllegalArgumentException.class, () -> fit.apply(new double[4]));
        assertThrows(IllegalArgumentException.class, () -> fit.apply(new double[]{1,2,Double.NaN}));
        assertThrows(IllegalArgumentException.class, () -> fit.apply(new double[]{0,1e307,0}));
    }
}
