/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.differential.LimmaEmpiricalBayes.*;

class LimmaEmpiricalBayesTest {
    private final double[][] x = {{1,0},{1,0},{1,0},{1,1},{1,1},{1,1}};
    private final double[][] c = {{0},{1}};
    private final double[][] y = {{1,2,4,5,3,6},{1,2,4,5,3,6},{1,2,4,5,3,6},{1,2,4,5,3,6}};
    private final double[][] p = {{.01,.03},{.04,.3},{.05,.05},{.08,.8}};
    private final double[][] b = {{-.5,1},{1,-.1},{-.2,1},{1,1}};

    @Test void infinitePriorUsesDifferentDenominators() {
        var r = fit(y,x,null,c,false,null);
        assertEquals(Double.POSITIVE_INFINITY,r.priorDf());
        assertEquals(16,r.totalDf());
        assertEquals(Double.POSITIVE_INFINITY,r.joint().df());
        assertEquals(1,r.joint().rank());
        assertEquals(7.0/3,r.posterior()[0],1e-12);
        assertEquals(7.0/3,r.fit().coefficients()[0][0],1e-12);
        assertEquals(3.5,r.joint().statistic()[0],1e-11);
        assertTrue(r.joint().p()[0] < r.p()[0][0]);
        assertEquals(r.p()[0][0],r.adjusted()[0][0]);
        assertTrue(Double.isFinite(r.logOdds()[0][0]));
    }

    @Test void treatUsesBothTailsAndNoJointTest() {
        var ordinary = fit(y,x,null,c,false,null);
        var zero = fit(y,x,null,c,false,0.);
        var large = fit(y,x,null,c,false,3.);
        assertEquals(ordinary.p()[0][0],zero.p()[0][0],1e-13);
        assertEquals(0,large.t()[0][0]);
        assertTrue(large.p()[0][0] > .5 && large.p()[0][0] < 1);
        assertNull(large.joint());
        assertNull(large.effectPrior());
        assertNull(large.logOdds());
        assertThrows(IllegalArgumentException.class, () -> fit(y,x,null,c,false,-.1));
    }

    @Test void shortFamiliesAndInvalidPosteriors() {
        var r = fit(new double[][]{y[0],y[1]},x,null,c,true,null);
        assertEquals(0,r.priorDf());
        assertArrayEquals(r.fit().variances(),r.posterior());
        assertThrows(IllegalArgumentException.class, () -> fit(new double[1][6],x,null,c,false,null));
    }

    @Test void separateAndGlobalPreserveSignsAndTies() {
        var separate = decide(p,b,Family.SEPARATE,.05,.5);
        assertEquals(.04,separate.adjusted()[0][0],1e-14);
        assertEquals(-1,separate.calls()[0][0]);
        assertEquals(0,separate.calls()[0][1]);
        var global = decide(p,b,Family.GLOBAL,.05,0);
        assertEquals(.08,global.adjusted()[0][0],1e-14);
        assertEquals(0,global.calls()[0][0]);
        assertEquals(.01,p[0][0]);
        assertEquals(0,decide(p,b,Family.SEPARATE,.05,.51).calls()[0][0]);
    }

    @Test void hierarchicalScreenAndConditionalCutoff() {
        var r = decide(new double[][]{{.001,.021},{.008,.2},{.4,.5},{.6,.9}},b,Family.HIERARCHICAL,.05,0);
        assertEquals(.025,r.cutoff(),1e-15);
        assertEquals(.008,r.screen()[0],1e-15);
        assertArrayEquals(new int[]{-1,1},r.calls()[0]);
        assertArrayEquals(new int[]{1,0},r.calls()[1]);
        assertArrayEquals(new double[]{1,1},r.adjusted()[2]);
        var none = decide(p,b,Family.HIERARCHICAL,.0001,0);
        assertEquals(0,none.cutoff());
        assertArrayEquals(new int[2],none.calls()[0]);
    }

    @Test void invalidFamilies() {
        assertThrows(IllegalArgumentException.class,()->decide(p,b,Family.SEPARATE,2,0));
        assertThrows(IllegalArgumentException.class,()->decide(p,x,Family.GLOBAL,.05,0));
        p[0][0] = Double.NaN;
        assertThrows(IllegalArgumentException.class,()->decide(p,b,Family.GLOBAL,.05,0));
    }
}
