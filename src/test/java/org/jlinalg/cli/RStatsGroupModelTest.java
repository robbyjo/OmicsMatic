/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;
import org.junit.jupiter.api.Test;

final class RStatsGroupModelTest {
    private static RStatsGroupModel weighted(double offset, double weightScale) {
        String[] group = {"B","A","C","A","B","B","C","C"};
        double[] response = {1,-2,7,4,3,8,9,5};
        double[] weights = {1,3,1,2,2,1,2,3};
        var model = new RStatsGroupModel();
        for (int i=0; i<group.length; i++)
            model.add(group[i],offset+response[i],weightScale*weights[i]);
        return model;
    }

    @Test void matchesGaussianGlmAnovaAndAbsoluteGroupMeanStandardErrors() {
        // stats::anova(glm(y~1,weights=w),glm(y~0+g,weights=w),test="F" or "Chisq")
        var model = weighted(0,1);
        var f = model.fit("F", null);
        assertEquals(8,f.n()); assertEquals(3,f.groups());
        assertEquals(5,f.dfResidual()); assertEquals(2,f.dfTest());
        assertEquals(196.4,f.nullDeviance(),1e-12);
        assertEquals(89.283333333333331,f.residualDeviance(),1e-12);
        assertEquals(107.11666666666667,f.devianceDifference(),1e-12);
        assertEquals(17.856666666666666,f.dispersion(),1e-13);
        assertEquals(2.9993466492439804,f.statistic(),1e-13);
        assertEquals(0.1393388690830259,f.pValue(),1e-13);
        assertEquals(List.of("B","A","C"),f.estimates().stream().map(RStatsGroupModel.Group::name).toList());
        assertArrayEquals(new long[]{3,2,3},f.estimates().stream().mapToLong(RStatsGroupModel.Group::n).toArray());
        assertArrayEquals(new double[]{4,5,6},f.estimates().stream().mapToDouble(RStatsGroupModel.Group::sumWeights).toArray());
        assertArrayEquals(new double[]{3.75,.4,20./3},f.estimates().stream().mapToDouble(RStatsGroupModel.Group::mean).toArray(),1e-14);
        assertArrayEquals(new double[]{2.112857464824986,1.8897971672466156,1.7251408960172243},
                f.estimates().stream().mapToDouble(RStatsGroupModel.Group::standardError).toArray(),1e-13);
        assertEquals(.049819607415170178,model.fit("Chisq",null).pValue(),1e-13);
        var known = model.fit("Chisq",2.);
        assertEquals(107.11666666666667/2,known.statistic(),1e-12);
        assertEquals(2.3439896337933562e-12,known.pValue(),1e-24);
        assertEquals(Math.sqrt(.5),known.estimates().get(0).standardError(),1e-15);
    }

    @Test void translatingResponsesAndRescalingAllPrecisionWeightsPreserveTheEstimatedTest() {
        var zero=weighted(0,1).fit("F",null);
        var other=weighted(1e14,8).fit("F",null);
        assertEquals(zero.nullDeviance()*8,other.nullDeviance(),1e-11);
        assertEquals(zero.residualDeviance()*8,other.residualDeviance(),1e-11);
        assertEquals(zero.devianceDifference()*8,other.devianceDifference(),1e-11);
        assertEquals(zero.statistic(),other.statistic(),1e-13);
        for (int i=0; i<3; i++)
            assertEquals(zero.estimates().get(i).standardError(),other.estimates().get(i).standardError(),1e-13);
    }

    @Test void betweenGroupSignalSurvivesRoundingOfTheTotalDeviance() {
        var m=new RStatsGroupModel();
        m.add("a",-1e8,1);m.add("a",1e8,1);m.add("b",1-1e8,1);m.add("b",1+1e8,1);
        var f=m.fit("F",null);
        assertEquals(f.residualDeviance(),f.nullDeviance());
        assertEquals(1,f.devianceDifference(),1e-14);
        assertTrue(f.statistic()>0);

        var large = new RStatsGroupModel();
        large.add("a",0,1); large.add("a",2e16,1);
        large.add("b",1e16,1); large.add("b",1e16+2,1);
        var contrast = large.fit("F",null);
        assertEquals(contrast.estimates().get(0).mean(),contrast.estimates().get(1).mean());
        assertEquals(1,contrast.devianceDifference(),1e-14);
    }

    @Test void emptySingleAndSaturatedModelsPreserveCountsAndIdentifiableQuantities() {
        var m=new RStatsGroupModel();
        var empty=m.fit("F",null);
        assertEquals(0,empty.n()); assertEquals(0,empty.groups());assertEquals(0,empty.dfTest());assertEquals(0,empty.dfResidual());
        assertTrue(empty.estimates().isEmpty()); assertTrue(Double.isNaN(empty.nullDeviance()));
        assertTrue(Double.isNaN(empty.statistic())); assertTrue(Double.isNaN(empty.pValue()));
        m.add("a",0,1);
        assertTrue(Double.isNaN(m.fit("F",null).estimates().get(0).standardError()));
        m.add("b",2,1);
        var saturated=m.fit("F",null);
        assertEquals(1,saturated.dfTest());assertEquals(0,saturated.dfResidual());
        assertTrue(Double.isNaN(saturated.pValue()));assertTrue(Double.isNaN(saturated.dispersion()));
        var known=m.fit("Chisq",2.);
        assertEquals(1,known.statistic(),1e-14);assertEquals(.31731050786291415,known.pValue(),1e-13);
        assertEquals(Math.sqrt(2),known.estimates().get(1).standardError(),1e-15);
        var one=new RStatsGroupModel();
        one.add("b",1,1);one.add("b",3,1);
        var noContrast=one.fit("F",null);
        assertEquals(0,noContrast.dfTest());assertTrue(Double.isNaN(noContrast.pValue()));
        assertEquals(2,noContrast.dispersion(),1e-14);
    }

    @Test void handlesPerfectFitAndIndeterminateZeroOverZero() {
        var m=new RStatsGroupModel();
        m.add("a",4,1);m.add("a",4,2);m.add("b",4,1);
        var flat=m.fit("F",null);
        assertEquals(0,flat.dispersion());assertTrue(Double.isNaN(flat.statistic()));
        m.add("c",8,1);
        for(String test:List.of("F","Chisq")) {
            var fit=m.fit(test,null);
            assertEquals(Double.POSITIVE_INFINITY,fit.statistic());assertEquals(0,fit.pValue());
            assertEquals(0,fit.estimates().get(0).standardError());
        }
    }

    @Test void rejectsInvalidInputsAndReportsOverflowWithoutDamagingPriorRows() {
        var m=new RStatsGroupModel();
        for(double bad:new double[]{0,-1,Double.NaN,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class,()->m.add("A",1,bad));
        assertThrows(IllegalArgumentException.class,()->m.add("A",Double.NaN,1));
        assertThrows(IllegalArgumentException.class,()->m.add(null,1,1));
        assertThrows(IllegalArgumentException.class,()->m.fit("LRT",null));
        assertThrows(IllegalArgumentException.class,()->m.fit("F",1.));
        for(double bad:new double[]{0,-1,Double.NaN,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class,()->m.fit("Chisq",bad));
        m.add("A",1,Double.MAX_VALUE);
        assertTrue(assertThrows(IllegalArgumentException.class,()->m.add("A",2,Double.MAX_VALUE)).getMessage().contains("Rescale"));
        assertEquals(1,m.fit("F",null).n());
    }
}
