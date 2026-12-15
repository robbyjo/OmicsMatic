/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.meta;

import static org.junit.jupiter.api.Assertions.*;
import org.junit.jupiter.api.Test;

class MetaforUnivariateTest {
    // metadat::dat.frank2008, published homozygous deletion vs insertion counts.
    private static final double[] EFFECT = {
        -.27266285816704139, -.20431548759766399, -.013345044582559296, .0026592581704342512};
    private static final double[] VI = {
        .015386576648339628, .015436280344525103, .015951517232831874, .003646935090313389};
    private static final double[] TOTAL = {2093,2201,2017,8772};

    @Test void genuineRemlSeparatesCoefficientAndHeterogeneityWeights() {
        var r=MetaforUnivariate.fit(EFFECT,VI,null,TOTAL,"REML","z",95);
        var inverse=MetaforUnivariate.fit(EFFECT,VI,null,null,"REML","z",95);
        assertEquals(-.067889126340784228,r.beta()[0],1e-12);
        assertEquals(.075670349604916753,r.se()[0],1e-12);
        assertEquals(.009030731845715928,r.tau2(),1e-12);
        assertEquals(5.481409262557213,r.qe(),1e-11);
        assertEquals(45.65561295265461,r.i2(),1e-9);
        assertEquals(.369628501355920625,r.qmp(),1e-12);
        assertEquals(inverse.tau2(),r.tau2(),0);
        assertNotEquals(inverse.beta()[0],r.beta()[0],1e-3);
    }

    @Test void genuineFixedModeratorAndSampleWeights() {
        double[][] x={{1032.0/2078},{1250.0/2348},{950.0/2012},{4387.0/8948}};
        var r=MetaforUnivariate.fit(EFFECT,VI,x,TOTAL,"FE","z",95);
        assertArrayEquals(new double[]{1.9174263665043305,-4.011717143057899},r.beta(),1e-10);
        assertArrayEquals(new double[]{1.3761234173537165,2.780890485188454},r.se(),1e-10);
        assertEquals(3.381710795622619,r.qe(),1e-10);
        assertEquals(1.6908553978113097,r.h2(),1e-10);
    }

    @Test void oneStudyAndUndispersedFixedEffects() {
        var r=MetaforUnivariate.fit(new double[]{.7},new double[]{.05},null,null,"REML","knha",95);
        assertEquals(.7,r.beta()[0],1e-14);
        assertEquals(.00174511869952891,r.pValue()[0],1e-13);
        assertEquals(0,r.qe());
        assertEquals(1,r.qep());
        assertEquals(0,r.tau2());
        var homogeneous=MetaforUnivariate.fit(new double[]{2,2},new double[]{1,2},null,null,"FE","z",95);
        assertEquals(0,homogeneous.i2());
        assertEquals(0,homogeneous.h2(),1e-12);
    }

    @Test void degenerateInputsAreExplicit() {
        assertThrows(IllegalArgumentException.class,() -> MetaforUnivariate.fit(EFFECT,VI,null,new double[4],"FE","z",95));
        assertThrows(IllegalArgumentException.class,() -> MetaforUnivariate.fit(EFFECT,VI,new double[][]{{1},{1},{1},{1}},null,"REML","z",95));
        assertThrows(IllegalArgumentException.class,() -> MetaforUnivariate.fit(EFFECT,new double[]{1,1,-1,1},null,null,"ML","z",95));
    }

    @Test void twoStudyExtremeRatioPreservesOriginalRoundedQAndI2() {
        var r=MetaforUnivariate.fit(new double[]{.25,3.72},new double[]{1e-16,3},null,
            new double[]{31,83},"REML","z",95);
        assertEquals(4.52045,r.tau2(),1e-12);
        assertEquals(3.010225,r.qe(),1e-12);
        assertEquals(60.108770086896392,r.i2(),1e-10);
    }

    @Test void qProfileReproducesOriginalRLimitsAndEmptySetQualifier() {
        var r=MetaforUnivariate.fit(EFFECT,VI,null,TOTAL,"REML","z",95);
        var ci=MetaforHeterogeneity.profile(EFFECT,VI,null,r,"REML",95);
        assertEquals(.25108623429195615,ci.intervals().get(0).ciUpper(),1e-11);
        assertEquals(95.894606941485236,ci.intervals().get(2).ciUpper(),1e-9);
        assertFalse(ci.emptySet());
        double[] y={2,2,2},v={.1,.1,.1};
        var equal=MetaforUnivariate.fit(y,v,null,null,"REML","z",95);
        var empty=MetaforHeterogeneity.profile(y,v,null,equal,"REML",95);
        assertTrue(empty.emptySet());
        assertEquals("<",empty.lowerSign());
        assertEquals("<",empty.upperSign());
        assertEquals(0,empty.intervals().get(0).ciUpper());
    }

    @Test void qProfileIdentifiesUpperEndpointBeyondDefaultCap() {
        double[] y={-20,20},v={1,2};
        var r=MetaforUnivariate.fit(y,v,null,null,"REML","z",95);
        var bounds=MetaforHeterogeneity.profile(y,v,null,r,"REML",95);
        assertEquals(">",bounds.upperSign());
        assertEquals(7985,bounds.intervals().get(0).ciUpper(),1e-9);
        assertEquals(157.739277987948753,bounds.intervals().get(0).ciLower(),1e-6);
    }
}
