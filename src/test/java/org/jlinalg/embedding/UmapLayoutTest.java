/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

final class UmapLayoutTest {
    private static final int[] ROW = {0,1,3,5,6};
    private static final int[] COL = {1,0,2,1,3,2};
    private static final double[] W = {1,1,1,1,0.001,0.001};

    private UmapLayout.Options options(int epochs) {
        return new UmapLayout.Options(2,epochs,42,"supplied",UmapLayout.curve(.1,1),1,5,1);
    }

    @Test void leastSquaresAndScale() {
        var c = UmapLayout.curve(.3,1);
        assertEquals(.99217561938, c.a(), 2e-5);
        assertEquals(1.11225338409, c.b(), 2e-5);
        var scaled = UmapLayout.curve(.6,2);
        assertEquals(c.b(), scaled.b(), 1e-10);
        assertEquals(c.a(), scaled.a()*Math.pow(2,2*c.b()),1e-10);
        assertThrows(IllegalArgumentException.class, () -> UmapLayout.curve(.3,.2));
        assertThrows(IllegalArgumentException.class, () -> UmapLayout.curve(0,0));
    }

    @Test void pruningAndInputOwnership() {
        double[][] positions = {{1,0},{3,5},{4,7},{6,10}};
        var r = UmapLayout.fit(ROW,COL,W,options(50),positions);
        assertEquals(2,r.retainedEdges());
        assertArrayEquals(new double[]{4,5},r.initial()[1]);
        assertArrayEquals(new double[]{3,5},positions[1]);
        assertTrue(Double.isNaN(r.coordinates()[3][0]));
        assertTrue(Double.isFinite(r.coordinates()[1][0]));
        assertEquals(.001,W[4]);
        assertEquals(3,UmapLayout.fit(ROW,COL,W,options(2000),positions).retainedEdges());
    }

    @Test void seededJitterAndInvalidInputs() {
        double[][] x = {{1,0},{1,0},{3,4},{4,5}};
        var first = UmapLayout.fit(ROW,COL,W,options(2),x);
        var second = UmapLayout.fit(ROW,COL,W,options(2),x);
        assertArrayEquals(first.coordinates()[1],second.coordinates()[1]);
        assertNotEquals(first.initial()[0][0],first.initial()[1][0]);
        assertThrows(IllegalArgumentException.class, () -> UmapLayout.fit(ROW,COL,W,options(3),null));
        assertThrows(IllegalArgumentException.class, () -> UmapLayout.fit(ROW,COL,W,options(3),new double[4][2]));
        double[] bad = W.clone();
        bad[1] = 0.5;
        assertThrows(IllegalArgumentException.class, () -> UmapLayout.fit(ROW,COL,bad,options(3),x));
        assertThrows(IllegalArgumentException.class, () -> UmapLayout.fit(ROW,new int[]{1,0,2,3,1,2},W,options(3),x));
    }
}
