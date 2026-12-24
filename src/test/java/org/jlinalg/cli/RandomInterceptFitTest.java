/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.ArrayList;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class RandomInterceptFitTest {
    private static RandomInterceptFit fit(String method,double shift,double scale) throws IOException {
        double[] y={2,4,3,7,4,8,7,9,8,12,10,13,16,18,13,17,16,22,19};
        int[] s={0,0,0,1,1,1,2,2,2,3,3,3,4,4,4,5,5,6,6};
        int[] c={0,1,2,0,1,2,0,1,2,0,1,2,0,1,2,0,2,1,2};
        for (int i=0;i<y.length;i++) y[i]=shift+scale*y[i];
        return new RandomInterceptFit(y,c,s,3,7,1,method,false,new ArrayList<>());
    }

    @Test void singleContrastMatchesItsSquaredT() throws Exception {
        double[] r={1,-1,0};
        for (String method : new String[]{"satterthwaite","kenward-roger","legacy"}) {
            var fit=fit(method,0,1);
            var t=fit.test(new double[][]{r});
            assertEquals(fit.degrees(r),t.denominator(),1e-6);
            assertEquals(Math.pow(fit.estimate(r),2)/fit.variance(r),t.statistic(),1e-6);
            assertTrue(t.p()>0 && t.p()<1);
            assertTrue(fit.fit.groupVariance()>0);
        }
    }
    @Test void inferenceIsStableUnderChangesOfUnits() throws Exception {
        var l=MixedFactorial.hypothesis("B",1,3);
        for (String method : new String[]{"satterthwaite","kenward-roger","legacy"}) {
            var a=fit(method,0,1);
            var b=fit(method,80,3);
            assertEquals(9*a.fit.residualVariance(),b.fit.residualVariance(),1e-4);
            assertEquals(a.test(l).statistic(),b.test(l).statistic(),1e-4);
            assertEquals(a.test(l).denominator(),b.test(l).denominator(),1e-4);
        }
    }
    @Test void designBasedDfAndInteraction() throws Exception {
        assertEquals(10,fit("legacy",0,1).degrees(new double[]{0,1,-1}));
        var l=MixedFactorial.hypothesis("A:B",2,3);
        assertArrayEquals(new double[]{1,0,-1,-1,0,1},l[0],1e-15);
        assertArrayEquals(new double[]{0,1,-1,0,-1,1},l[1],1e-15);
    }
    @Test void singularBoundaryIsExplicit() throws Exception {
        double[] y={1,-1,3,-3,-4,4,2,-2};
        int[] c={0,1,0,1,0,1,0,1},s={0,0,1,1,2,2,3,3};
        var warnings=new ArrayList<String>();
        assertThrows(IOException.class,()->new RandomInterceptFit(y,c,s,2,4,1,"satterthwaite",false,warnings));
        var b=new RandomInterceptFit(y,c,s,2,4,1,"kenward-roger",true,warnings);
        assertTrue(b.fit.singular());
        assertEquals("legacy",b.method);
        assertFalse(warnings.isEmpty());
    }
}
