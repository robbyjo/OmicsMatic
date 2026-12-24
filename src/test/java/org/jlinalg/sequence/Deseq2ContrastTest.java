/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class Deseq2ContrastTest {
    private final double[] nf={1,1,1,1};
    private final int[] y={10,10,30,30};
    private final Deseq2Fit model=new Deseq2Fit(new double[][]{{1,0},{1,0},{1,1},{1,1}},.5);

    @Test void sumUsesCovarianceAndDoesNotMutateInputs() {
        var fit=model.fit(y,nf,.2);
        double[] weights={1,1};
        var contrast=model.contrast(weights);
        weights[0]=0;
        var c=contrast.evaluate(fit,y,nf,.2);
        assertEquals(fit.beta()[0]+fit.beta()[1],c.effect(),1e-14);
        // Independent 2 by 2 inverse for the two weighted design rows.
        double log2=Math.log(2), lambda=1e-6/(log2*log2);
        double a=2/(1/fit.mu()[0]+.2), b=2/(1/fit.mu()[2]+.2);
        double det=(a+b+lambda)*(b+lambda)-b*b;
        double v0=lambda/det, v1=(a+lambda)/det;
        assertEquals(Math.sqrt(a*v0*v0+b*(v0+v1)*(v0+v1))/log2,c.se(),1e-13);
        assertFalse(c.zeroed());
        assertTrue(c.se()<fit.se()[1]);
        var reverse=model.contrast(new double[]{-2,-2}).evaluate(fit,y,nf,.2);
        assertEquals(-2*c.effect(),reverse.effect(),1e-14);
        assertEquals(2*c.se(),reverse.se(),1e-14);
    }

    @Test void signedColumnsCancelOnlyForBinarySupportOfMixedWeights() {
        var x=new Deseq2Fit(new double[][]{{1,-1},{1,-1},{1,0},{1,0}},.5);
        // Synthetic optimizer return. The zero-count cell can require a retry.
        var fit=new Deseq2Fit.Estimate(new double[]{-5,-7},new double[]{1,1},nf,nf,-1,100);
        int[] counts={4,7,0,0};
        var c=x.contrast(new double[]{1,-1}).evaluate(fit,counts,nf,.1);
        assertTrue(c.zeroed());
        assertEquals(0,c.effect());
        assertTrue(c.se()>0);
        var same=x.contrast(new double[]{1,1}).evaluate(fit,counts,nf,.1);
        assertFalse(same.zeroed());
        assertEquals(-12,same.effect());
    }

    @Test void interceptContrastUsesMinmuAndRidgeEvenWhenTheFitDoesNot() {
        var x=new Deseq2Fit(new double[][]{{1},{1},{1},{1}},40);
        var fit=x.fit(y,nf,.1);
        var c=x.contrast(new double[]{-1}).evaluate(fit,y,nf,.1);
        double l=Math.log(2), w=4*40.0/(1+.1*40);
        assertEquals(Math.sqrt(w)/(w+1e-6/(l*l))/l,c.se(),1e-14);
        assertEquals(-fit.beta()[0],c.effect());
        assertNotEquals(fit.se()[0],c.se());
    }

    @Test void rejectInvalidRowsAndWeights() {
        var fit=model.fit(y,nf,.2);
        for (double[] c:new double[][]{{1},{0,0},{1,Double.NaN},{Double.POSITIVE_INFINITY,-1}})
            assertThrows(IllegalArgumentException.class,()->model.contrast(c));
        var contrast=model.contrast(new double[]{0,1});
        assertThrows(IllegalArgumentException.class,()->contrast.evaluate(fit,new int[4],nf,.2));
        assertThrows(IllegalArgumentException.class,()->contrast.evaluate(fit,y,nf,0));
        assertThrows(IllegalArgumentException.class,()->contrast.evaluate(fit,y,new double[4],.2));
    }
}
