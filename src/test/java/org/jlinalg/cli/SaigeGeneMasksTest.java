package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.util.*;
import org.junit.jupiter.api.Test;

class SaigeGeneMasksTest {
    private static final int[] Y={0,1,0,1,0,1,0,1};
    private static SaigeGeneMasks.Settings settings(SaigeGeneMasks.Weights weights) {
        return new SaigeGeneMasks.Settings(List.of("A;B","A","B"),List.of(.5),0,.5,1,2,weights,0,10,5);
    }
    private static SaigeGeneMasks.Member member(String id,String annotation,String weight,double... g) {
        return new SaigeGeneMasks.Member(id,annotation,weight,SaigeGenotypes.calculatePlink(g,Y,
                SaigeGenotypes.AlleleOrder.ALT_FIRST,SaigeGenotypes.Missing.BEST_GUESS));
    }
    private static List<SaigeGeneMasks.Member> members(String a,String b,String c) {
        return List.of(member("v1","A",a,0,1,0,0,0,0,0,0),
                member("v2","A",b,0,1,2,0,0,0,0,0),member("v3","B",c,0,0,1,1,0,0,0,0));
    }
    @Test void overlappingUltraRareCarriersUseMaximumRatherThanSum() throws Exception {
        var rows=SaigeGeneMasks.calculate(members(null,null,null),settings(SaigeGeneMasks.Weights.BETA_1_25),8,Y);
        var both=rows.get(0);assertEquals(List.of("v2"),both.rare());assertEquals(List.of("v1","v3"),both.ultraRare());
        assertEquals(6,both.minorCount());assertEquals(3,both.caseMinorCount());assertEquals(3,both.controlMinorCount());
        assertEquals(4,rows.get(1).minorCount());assertEquals(2,rows.get(2).minorCount());
    }
    @Test void customizedCollapseChangesCountsButDoesNotWeightRareMac() throws Exception {
        var both=SaigeGeneMasks.calculate(members("0.5","2","2"),settings(SaigeGeneMasks.Weights.CUSTOM_NONNEGATIVE),8,Y).get(0);
        assertEquals(7.5,both.minorCount());assertEquals(3.5,both.caseMinorCount());assertEquals(4,both.controlMinorCount());
        assertEquals(6,both.burdenSelectionMac()); // selection uses the original unweighted count
    }
    @Test void allZeroCustomWeightsRetainOriginalBetaFallback() throws Exception {
        var zero=SaigeGeneMasks.calculate(members("0","0","0"),settings(SaigeGeneMasks.Weights.CUSTOM_NONNEGATIVE),8,Y);
        var beta=SaigeGeneMasks.calculate(members(null,null,null),settings(SaigeGeneMasks.Weights.BETA_1_25),8,Y);
        assertEquals(beta,zero);
    }
    @Test void equalWeightsExplicitlyOverrideOriginalTokens() throws Exception {
        assertEquals(SaigeGeneMasks.calculate(members(null,null,null),settings(SaigeGeneMasks.Weights.BETA_1_25),8,Y),
                SaigeGeneMasks.calculate(members("NaN","-4","arbitrary"),settings(SaigeGeneMasks.Weights.EQUAL),8,Y));
    }
    @Test void homozygoteDosageTwoSurvivesCollapse() throws Exception {
        var m=member("hom","A",null,0,2,0,0,0,0,0,0);
        var row=SaigeGeneMasks.calculate(List.of(m),settings(SaigeGeneMasks.Weights.BETA_1_25),8,Y).get(1);
        assertEquals(2,row.minorCount());assertEquals(2,row.caseMinorCount());assertEquals(List.of("hom"),row.ultraRare());
    }
    @Test void geneQcUsesPostImputationInsteadOfInitialFrequency() throws Exception {
        var g=SaigeGenotypes.calculatePlink(new double[]{0,1,Double.NaN,0},null,
                SaigeGenotypes.AlleleOrder.ALT_FIRST,SaigeGenotypes.Missing.BEST_GUESS);
        assertTrue(SaigeGenotypes.passesOriginalQc(g.summary(),.15,.5,.25));
        var s=new SaigeGeneMasks.Settings(List.of("A"),List.of(.5),.15,.5,.25,2,SaigeGeneMasks.Weights.BETA_1_25,0,10,5);
        var row=SaigeGeneMasks.calculate(List.of(new SaigeGeneMasks.Member("missing","A",null,g)),s,4,null).get(0);
        assertFalse(row.hasTestComponent());assertTrue(row.ultraRare().isEmpty());assertEquals("empty-or-zero-collapsed-mask",row.omission());
    }
    @Test void sourceKeepsPreCleanupCollapsedMacWhileCountsFollowCleanup() throws Exception {
        var s=new SaigeGeneMasks.Settings(List.of("A"),List.of(.5),0,.5,1,2,SaigeGeneMasks.Weights.CUSTOM_NONNEGATIVE,.5,10,5);
        var row=SaigeGeneMasks.calculate(List.of(member("v","A",".5",0,1,0,0,0,0,0,0)),s,8,Y).get(0);
        assertEquals(.5,row.minorCount());assertEquals(0,row.caseMinorCount());assertEquals(0,row.controlMinorCount());
        assertEquals(1,row.burdenSelectionMac()); // the original source quantities are deliberately distinct
    }
    @Test void sourceMajorOrientationOfCollapsedWeightedCallsIsRetained() throws Exception {
        var g=SaigeGenotypes.calculatePlink(new double[]{0,1,0,0},null,
                SaigeGenotypes.AlleleOrder.ALT_FIRST,SaigeGenotypes.Missing.BEST_GUESS);
        var s=new SaigeGeneMasks.Settings(List.of("A"),List.of(.5),0,.5,1,2,SaigeGeneMasks.Weights.CUSTOM_NONNEGATIVE,0,10,0);
        var row=SaigeGeneMasks.calculate(List.of(new SaigeGeneMasks.Member("v","A","5",g)),s,4,null).get(0);
        assertEquals(3,row.minorCount()); // min(5,8-5), no invented weight normalization
    }
    @Test void duplicateMembersAndInvalidWeightsAreNotRepaired() {
        var m=members(null,null,null).get(0);
        assertThrows(IOException.class,()->SaigeGeneMasks.calculate(List.of(m,m),settings(SaigeGeneMasks.Weights.BETA_1_25),8,Y));
        for(String token:List.of("NaN","Inf","-0.25","abc"))
            assertThrows(IOException.class,()->SaigeGeneMasks.calculate(members(token,"1","1"),settings(SaigeGeneMasks.Weights.CUSTOM_NONNEGATIVE),8,Y));
    }
    @Test void literalMasksAndCapacityShapeAreExplicit() {
        for(List<String> masks:List.of(List.<String>of(),List.of("A","A"),List.of("Cauchy"),List.of("A:B"),List.of("A;")))
            assertThrows(IllegalArgumentException.class,()->new SaigeGeneMasks.Settings(masks,List.of(.5),0,.5,1,2,SaigeGeneMasks.Weights.EQUAL,0,10,5));
        assertThrows(IllegalArgumentException.class,()->new SaigeGeneMasks.Settings(List.of("A"),List.of(.5,.01),0,.5,1,2,SaigeGeneMasks.Weights.EQUAL,0,10,5));
        assertThrows(IOException.class,()->SaigeGeneMasks.calculate(members(null,null,null),settings(SaigeGeneMasks.Weights.EQUAL),4,null));
    }
}
