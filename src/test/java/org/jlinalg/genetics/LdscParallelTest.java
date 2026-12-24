/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class LdscParallelTest {
    private static final double[][] ID={{1,0},{0,1}};

    @Test void columnwiseLowerTriangleIncludesDiagonals() {
        assertArrayEquals(new double[]{5,3,1},LdscParallel.packedValues(new double[]{3,2,0,3,0,3},3),1e-12);
    }

    @Test void rankwiseTypeSevenInterpolationAndRecrossing() {
        double[][] draws={{1.3,.8,.2},{1.7,1,.4},{1.4,.9,.3}};
        var r=LdscParallel.compare(new double[]{1.5,.95,.55},draws,.75);
        assertArrayEquals(new double[]{1.55,.95,.35},r.thresholds(),1e-14);
        assertEquals(0,r.beforeFirstBelow());
        assertEquals(3,r.lastAbove());
        assertEquals(1.3,draws[0][0]);
    }

    @Test void tiesNeverTriggerStrictCrossing() {
        var r=LdscParallel.compare(new double[]{2,1},new double[][]{{2,1}},1);
        assertEquals(-1,r.beforeFirstBelow());
        assertEquals(-1,r.lastAbove());
        assertEquals(1,LdscParallel.compare(new double[]{2,.9},new double[][]{{2,1}},0).beforeFirstBelow());
    }

    @Test void sourceToleranceTruncatesOnlyTinyNegativeRoots() {
        double[][] v={{1,0,0},{0,0,0},{0,0,-1e-7}};
        assertTrue(LdscParallel.minimum(v,2,false)<0);
        var draws=LdscParallel.simulate(ID,v,true,10,8,true);
        assertEquals(8,draws.get("FULL").length);
        for (var row:draws.get("FULL")) assertEquals(0.0,Math.min(Math.abs(row[0]-1),Math.abs(row[1]-1)),1e-13);
        v[2][2]=-1.01e-6;
        assertThrows(IllegalArgumentException.class,()->LdscParallel.simulate(ID,v,true,10,8,false));
    }

    @Test void singularMatricesDoNotInventKmo() {
        assertTrue(Double.isNaN(LdscParallel.kmo(ID).overall()));
        assertTrue(Double.isNaN(LdscParallel.kmo(new double[][]{{1,1},{1,1}}).overall()));
        assertArrayEquals(new double[]{3,-1},LdscParallel.values(new double[][]{{1,2},{2,1}},true),1e-12);
    }

    @Test void equicorrelatedTraitsHaveKnownKmo() {
        var x=LdscParallel.kmo(new double[][]{{1,.5,.5},{.5,1,.5},{.5,.5,1}});
        assertEquals(9./13,x.overall(),1e-12);
        for (double value:x.perTrait()) assertEquals(9./13,value,1e-12);
    }

    @Test void theTwoProfilesHaveDifferentNullScales() {
        double[][] s={{.3,.1},{.1,.8}};
        assertThrows(IllegalArgumentException.class,()->LdscParallel.values(s,true));
        assertArrayEquals(new double[]{.8,.3},
                LdscParallel.simulate(s,new double[3][3],false,5,1,false).get("FULL")[0],1e-14);
    }

    @Test void firstDrawUsesRInversionAndTheCovarianceOrientation() {
        // set.seed(42) in R, with only the covariance varying by 0.2 times a standard normal.
        double[][] v={{0,0,0},{0,.04,0},{0,0,0}};
        var d=LdscParallel.simulate(ID,v,true,42,2,false);
        double delta=.2*1.3709584471466685;
        assertArrayEquals(new double[]{1+delta,1-delta},d.get("FULL")[0],1e-12);
    }
}
