/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class GleanrOverlapTest {
    private static final double[] SD={1,1,1};

    private static double[][] mat(double a,double b,double c) {
        return new double[][]{{1,a,b},{a,1,c},{b,c,1}};
    }

    @Test void completeLinkageIsNotConnectivityAndIncludesBoundary() {
        assertArrayEquals(new int[]{1,1,2},GleanrOverlap.groups(mat(-.5,.1,.5),.2));
        assertArrayEquals(new int[]{1,1,1},GleanrOverlap.groups(mat(-.5,.2,.5),.2));
        assertArrayEquals(new int[]{1,2,1},GleanrOverlap.groups(mat(0,.55,.4),.2));
    }

    @Test void jointScaleMaskShrinkAndRightWhiten() {
        var input=mat(-.6,.01,.1);
        var f=GleanrOverlap.fit(input,mat(.06,.8,.9),new double[]{1,2,1},.2);
        assertEquals(-.6,input[0][1]);
        assertEquals(-.3,f.scaled()[0][1]);
        assertEquals(0,f.blocked()[1][2]);
        assertEquals(.01,f.gamma(),1e-15);
        assertEquals(-.297,f.adjusted()[0][1],1e-15);
        assertEquals(.703,f.minEigenvalue(),1e-13);
        assertEquals(0,f.whitener()[1][0]);
        assertEquals(.297/Math.sqrt(1-.297*.297),f.whitener()[0][1],1e-14);
        assertTrue(f.residual()<1e-12);
    }

    @Test void lowerTriangleGroupsAndUpperWhitens() {
        var x=mat(.1,.01,.01);
        x[1][0]=.6;
        var f=GleanrOverlap.fit(x,mat(.01,0,0),SD,.2);
        assertEquals(1,f.retained());
        assertEquals(.1*(1-f.gamma()),f.whiteningInput()[1][0],1e-15);
        assertEquals(.6*(1-f.gamma()),f.adjusted()[1][0],1e-15);
        assertTrue(f.residual()<1e-12);
    }

    @Test void identityDoesNotInventShrinkage() {
        var f=GleanrOverlap.fit(mat(.01,.05,.02),mat(.1,.1,.1),SD,.2);
        assertTrue(Double.isNaN(f.gamma()));
        assertEquals(0,f.retained());
        assertArrayEquals(new double[]{0,1,0},f.whitener()[1]);
    }

    @Test void archivedReaderCoercesGloballyButPreservesOutlierSign() {
        var f=GleanrOverlap.fit(mat(-1.1,-.1,0),mat(.01,.01,.01),SD,.2);
        assertEquals(1,f.coerced());
        assertEquals(2,f.flipped());
        assertEquals(-.98,f.scaled()[0][1]);
        assertEquals(.1,f.scaled()[0][2]);
    }

    @Test void failForInvalidGammaIndefiniteOrNumericallySingularInput() {
        assertThrows(IllegalArgumentException.class,()->GleanrOverlap.fit(mat(.25,0,0),mat(.3,0,0),SD,.2));
        assertThrows(IllegalArgumentException.class,()->GleanrOverlap.fit(mat(.9,.9,-.9),mat(.01,.01,.01),SD,.2));
        assertThrows(IllegalArgumentException.class,()->GleanrOverlap.fit(mat(1-1e-10,0,0),mat(0,0,0),SD,.2));
        assertThrows(IllegalArgumentException.class,()->GleanrOverlap.fit(mat(.2,0,0),mat(.1,0,0),new double[]{1e-200,1e-200,1},.2));
    }
}
