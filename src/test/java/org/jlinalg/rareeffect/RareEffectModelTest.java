/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.rareeffect;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class RareEffectModelTest {
    private final double[] y = {3,2,-1,.5,-1,-.8,.2,-2};
    private final double[][] g = {{1},{1},{0},{0},{0},{0},{0},{0}};
    private double variance() {
        return new org.apache.commons.math3.stat.descriptive.moment.Variance().evaluate(y);
    }
    @Test void marginalLikelihoodAndMomentMatchArchivedRReference() {
        var fit = RareEffectModel.fit(g,new int[]{1},y,variance(),null,null,null,false);
        var group = fit.components()[1];
        assertEquals(2.28771429795133,fit.effect()[0],2e-7);
        assertEquals(.185587599149746,group.delta(),2e-7);
        assertEquals(15.2632966017463,group.tau(),2e-5);
        assertEquals(5.71928571428571,group.moment(),1e-12);
        assertEquals(1/(2/variance()+1/group.tau()),fit.pev()[0],1e-12);
        assertEquals(1,fit.sign()); assertFalse(fit.joint());
    }
    @Test void oneColumnRidgeHasDistinctFrequentistVariance() {
        var fit = RareEffectModel.fit(g,new int[]{1},y,variance(),null,null,null,true);
        double d = fit.components()[1].delta();
        assertEquals(5/(2+d),fit.effect()[0],1e-12);
        assertEquals(variance()*2/((2+d)*(2+d)),fit.pev()[0],1e-12);
        assertEquals(2,fit.ridgeIterations());
    }
    @Test void conditionalFirthUsesArchivedGenotypeLeverageAndOffsets() {
        double[][] matrix={{1,1},{1,0},{0,0},{0,1},{0,0},{0,1},{0,0},{0,0}};
        double[] phenotype={1,1,0,0,1,0,0,0}, offset={.1,-.4,.15,.45,-.25,.05,.15,-.45};
        var base=RareEffectFirth.nullModel(phenotype,offset);
        var fit=RareEffectFirth.group(matrix,new int[]{0,1},phenotype,offset,base,.4);
        assertArrayEquals(new double[]{.966470752859234,-.323185285743770},fit.beta(),2e-11);
        assertEquals(0,fit.fallbacks());
    }
    @Test void threeNonredundantAnnotationsUseJointPrecision() {
        double[][] matrix={{1,1,0},{1,0,0},{0,1,0},{0,0,1},{0,0,0},{0,0,1},{0,0,0},{0,0,0}};
        var fit=RareEffectModel.fit(matrix,new int[]{0,1,2},y,variance(),null,null,null,false);
        assertTrue(fit.joint()); assertTrue(fit.pev()[0]>0);
        assertEquals(Math.signum(fit.effect()[0]),fit.sign());
        for(var c:fit.components()) assertTrue(Double.isFinite(c.jointMoment()));
    }
}
