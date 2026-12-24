/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.RetentionRegression.fit;
import org.junit.jupiter.api.Test;

final class RetentionRegressionTest {
    private static final double NA=Double.NaN;
    private final double[] y={.1,.2,.19,.29,.47,.05,.11,.15,.21,.42,NA,.22};
    private final double[] g={0,1,1,2,2,0,0,1,1,2,1,NA};
    private final double[][] cov={{3,1},{2,0},{1,1},{4,1},{7,0},{8,1},{NA,1},{2,0},{5,1},{6,1},{6,1},{4,0}};

    @Test void primaryMatchesR() {
        // R 4.6.1 summary(lm(y ~ g)) with missing outcomes and calls.
        var r=fit(y,g,null);
        assertEquals("ok",r.status());
        assertEquals(10,r.n()); assertEquals(8,r.df());
        assertEquals(.15333333333333332,r.beta(),1e-14);
        assertEquals(.024162355937375896,r.se(),1e-14);
        assertEquals(6.3459595467736403,r.t(),1e-12);
        assertEquals(.00022156770770758333,r.p(),1e-15);
        assertEquals(-8.4147823370510544,r.logP(),1e-12);
        assertEquals(r,fit(y,g,new double[g.length][0]));
    }

    @Test void adjustedMatchesR() {
        // R 4.6.1 summary(lm(y ~ x + z + g)) loses one more row for missing x.
        var r=fit(y,g,cov);
        assertEquals("ok",r.status());
        assertEquals(9,r.n()); assertEquals(5,r.df());
        assertEquals(.15597619047619052,r.beta(),1e-14);
        assertEquals(.028391814396345888,r.se(),1e-14);
        assertEquals(5.4937028080975736,r.t(),1e-12);
        assertEquals(.0027287692512859819,r.p(),1e-14);
        assertEquals(-5.9039045951415963,r.logP(),1e-12);
        for (double[] row:cov) row[0]*=1e180;
        assertEquals(r.beta(),fit(y,g,cov).beta(),1e-14);
    }

    @Test void reversingDosageReversesSlopeOnly() {
        var r=fit(y,g,cov);
        for (int i=0;i<g.length;i++) g[i]=2-g[i];
        var reversed=fit(y,g,cov);
        assertEquals(-r.beta(),reversed.beta(),1e-14);
        assertEquals(r.se(),reversed.se(),1e-14);
        assertEquals(r.logP(),reversed.logP(),1e-12);
    }

    @Test void incompatibleDimensionsAndInfinitiesAreInvalid() {
        assertThrows(IllegalArgumentException.class,()->fit(y,new double[1],null));
        assertThrows(IllegalArgumentException.class,()->fit(y,g,new double[2][1]));
        cov[1]=new double[1];
        assertThrows(IllegalArgumentException.class,()->fit(y,g,cov));
        y[0]=Double.POSITIVE_INFINITY;
        assertThrows(IllegalArgumentException.class,()->fit(y,g,null));
    }

    private static void rejected(String reason,RetentionRegression.Fit r) {
        assertEquals(reason,r.status());
        assertTrue(Double.isNaN(r.beta()) && Double.isNaN(r.se()) && Double.isNaN(r.t()));
        assertTrue(Double.isNaN(r.p()) && Double.isNaN(r.logP()));
    }

    @Test void failedFitsCannotBeLeads() {
        rejected("insufficient_df",fit(new double[]{.1,.2,NA},new double[]{2,1,0},null));
        rejected("constant_pi",fit(new double[g.length],g,null));
        rejected("constant_genotype",fit(y,new double[g.length],null));
        for (double[] row:cov) row[1]=row[0];
        rejected("singular_covariates",fit(y,g,cov));
        for (int i=0;i<g.length;i++) cov[i][1]=g[i];
        rejected("aliased_genotype",fit(y,g,cov));
        for (int i=0;i<g.length;i++) cov[i][1]=g[i]+i*1e-10;
        rejected("aliased_genotype",fit(y,g,cov));
    }

    @Test void numericallyExactFitsAreFlagged() {
        for (int i=0;i<g.length;i++) y[i]=.15+.23*g[i];
        rejected("perfect_fit",fit(y,g,null));
        rejected("perfect_fit",fit(y,g,cov));
    }

    @Test void extremeSignificancePreservesNaturalLogTail() {
        double[] x=new double[240], response=new double[240];
        for (int i=0;i<x.length;i++) {
            x[i]=i%3;
            response[i]=.15+.2*x[i]+(i%2==0?-1:1)*1e-4;
        }
        var r=fit(response,x,null);
        assertEquals("ok",r.status());
        assertEquals(238,r.df());
        assertEquals(0,r.p());
        // log(2) + pt(-abs(coef(summary(lm(response~x)))[2,3]),238,log.p=TRUE)
        assertEquals(-1763.72745905171,r.logP(),1e-8);
    }
}
