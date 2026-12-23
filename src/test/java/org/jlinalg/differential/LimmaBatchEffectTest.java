/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class LimmaBatchEffectTest {
    private static double[][] pairs(int n) {
        double[][] x = new double[n][2];
        for (int i = 0; i < n; i++) x[i] = new double[]{1,i < n/2 ? 1 : -1};
        return x;
    }

    @Test void robustMatchesMassRlmWithAndWithoutPrecisionWeights() {
        double[][] x = pairs(10);
        var model = new LimmaBatchEffect(x,1,true);
        x[0][0] = 9;
        double[] y = {6,7,6.5,6.8,80,1,3,2,2.2,2.1};
        double[] w = {1,3,4,1,1,1,1,2,3,1};
        // MASS 7.3-65, rlm(x, y, weights=w), default Huber fit.
        var a = model.fit(y,null);
        assertArrayEquals(new double[]{4.433394778597882,2.3336253967488307},a.coefficients(),1e-11);
        var b = model.fit(y,w);
        assertArrayEquals(new double[]{4.4288754707140496,2.318863104096062},b.coefficients(),1e-11);
        assertTrue(a.converged() && b.converged());
        assertEquals(7,a.iterations());
        assertEquals(6,b.iterations());
        assertEquals(80,y[4]);
        assertEquals(4,w[2]);
        assertEquals(80-b.coefficients()[1],b.adjusted()[4],1e-13);
    }

    @Test void robustInsufficientDataAndSingularModelsAreDistinct() {
        var model = new LimmaBatchEffect(pairs(6),1,true);
        double[] y = {2,2,2,5,5,5};
        var fit = model.fit(y,new double[]{1,0,0,0,0,1});
        assertFalse(fit.converged());
        assertArrayEquals(y,fit.adjusted());
        assertTrue(Arrays.stream(fit.coefficients()).allMatch(Double::isNaN));
        assertThrows(IllegalArgumentException.class,() -> model.fit(y,new double[]{1,1,1,0,0,0}));
        assertTrue(model.fit(new double[6],null).converged());
    }

    @Test void saturatedFitWithSkippedColumnPreservesOriginalOrderAndScale() {
        double[][] x = {{1,1,1e100,0},{1,1,0,1e-100},{1,1,0,0}};
        var a = new LimmaBatchEffect(x,2,false).fit(new double[]{8,2,3},null);
        assertEquals(3,a.rank());
        assertEquals(3,a.coefficients()[0],1e-12);
        assertTrue(Double.isNaN(a.coefficients()[1]));
        assertEquals(5,a.coefficients()[2]*1e100,1e-12);
        assertEquals(-1,a.coefficients()[3]*1e-100,1e-12);
        assertArrayEquals(new double[]{3,3,3},a.adjusted(),1e-12);
    }

    @Test void detectNonfiniteOrIncompatibleInput() {
        var model = new LimmaBatchEffect(pairs(2),1,false);
        assertThrows(IllegalArgumentException.class,() -> new LimmaBatchEffect(pairs(2),2,false));
        assertThrows(IllegalArgumentException.class,() -> model.fit(new double[1],null));
        assertThrows(IllegalArgumentException.class,() -> model.fit(new double[2],new double[3]));
        assertThrows(IllegalArgumentException.class,() -> model.fit(new double[]{1,Double.NEGATIVE_INFINITY},null));
        assertThrows(IllegalArgumentException.class,() -> model.fit(new double[]{1,Double.MAX_VALUE},new double[]{1,9}));
    }
}
