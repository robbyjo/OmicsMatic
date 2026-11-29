/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.*;
import java.util.concurrent.CancellationException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.CellTypistInference.*;

class CellTypistInferenceTest {
    private static final Limits L=Limits.defaults();
    private static Model binary(double coefficient,double intercept,double mean,double scale,boolean center) {
        return new Model(Edition.CELLTYPIST_1_6_0,List.of("G"),List.of("Low","High"),
            new double[][]{{coefficient}},new double[]{intercept},new double[]{mean},new double[]{scale},center,L);
    }
    private static Query query(double...values) {
        var cells=new ArrayList<String>();for(int i=0;i<values.length;i++)cells.add("cell"+i);
        return new Query(cells,List.of("G"),values,L);
    }
    @Test void binaryExpansionRetainsSignedZeroAndFirstClassTie() {
        var p=predictNormalized(binary(0,0,0,1,true),query(0),Mode.BEST_MATCH,.5,L,()->false);
        assertEquals(List.of("Low"),p.labels());assertEquals(Double.doubleToRawLongBits(-0.0),Double.doubleToRawLongBits(p.margin(0,0)));
        assertEquals(Double.doubleToRawLongBits(0.0),Double.doubleToRawLongBits(p.margin(0,1)));assertEquals(.5,p.probability(0,0));assertEquals(.5,p.probability(0,1));
    }
    @Test void probabilityMatchUsesStrictThresholdAndModelOrder() {
        var m=binary(0,0,0,1,true);
        var empty=predictNormalized(m,query(0),Mode.PROB_MATCH,.5,L,()->false);
        assertEquals(List.of("U"),empty.labels());assertEquals(1,empty.sourceLabelWidth());assertEquals("SOURCE_UNASSIGNED_LABEL_TRUNCATED",empty.warnings().get(0).code());
        assertEquals(List.of("Low|High"),predictNormalized(m,query(0),Mode.PROB_MATCH,Math.nextDown(.5),L,()->false).labels());
        assertEquals(List.of("U"),predictNormalized(m,query(0),Mode.PROB_MATCH,1.0,L,()->false).labels());
        assertEquals(List.of("Unas","High"),predictNormalized(binary(1,0,0,1,true),query(0,1),Mode.PROB_MATCH,.5,L,()->false).labels());
    }
    @Test void multiclassProbabilitiesAreIndependentSigmoids() {
        var m=new Model(Edition.CELLTYPIST_1_6_3,List.of("G"),List.of("Z","A","B"),new double[][]{{0},{0},{0}},new double[]{2,1,0},new double[]{0},new double[]{1},true,L);
        var p=predictNormalized(m,query(0),Mode.PROB_MATCH,.5,L,()->false);
        assertEquals(List.of("Z|A"),p.labels());assertEquals(1/(1+Math.exp(-2)),p.probability(0,0));
        assertTrue(p.probability(0,0)+p.probability(0,1)+p.probability(0,2)>2);
    }
    @Test void missingModelGenesAreOmittedAndQueryOrderIsRetained() {
        var m=new Model(Edition.CELLTYPIST_1_6_0,List.of("G1","G2","G3"),List.of("L","H"),new double[][]{{2,3,999}},new double[]{0},new double[]{12,-11,100},new double[]{1,1,1},true,L);
        var q=new Query(List.of("one"),List.of("extra","G2","G1"),new double[]{7,0,0},L);
        var p=predictNormalized(m,q,Mode.BEST_MATCH,.5,L,()->false);
        assertEquals(List.of("G2","G1"),p.matchedGenes());assertEquals(6,p.margin(0,1));assertEquals(List.of("H"),p.labels());
    }
    @Test void clippingHasNoNegativeFloorAndWithMeanFalseDoesNotCenter() {
        assertEquals(10,predictNormalized(binary(1,0,0,.1,true),query(2),Mode.BEST_MATCH,.5,L,()->false).margin(0,1));
        assertEquals(-50,predictNormalized(binary(1,0,50,1,true),query(0),Mode.BEST_MATCH,.5,L,()->false).margin(0,1));
        assertEquals(2,predictNormalized(binary(1,0,50,1,false),query(2),Mode.BEST_MATCH,.5,L,()->false).margin(0,1));
    }
    @Test void noIdentifierSuffixRepairOrZeroOverlapImputation() {
        var q=new Query(List.of("one"),List.of("G.1"),new double[]{1},L);
        assertThrows(IllegalArgumentException.class,()->predictNormalized(binary(1,0,0,1,true),q,Mode.BEST_MATCH,.5,L,()->false));
        assertThrows(IllegalArgumentException.class,()->new Query(List.of("one"),List.of("G","G"),new double[]{1,2},L));
    }
    @Test void nonfiniteInputAndOverflowCannotProduceCompletedPrediction() {
        assertThrows(IllegalArgumentException.class,()->query(Double.NaN));
        assertThrows(IllegalArgumentException.class,()->binary(1,0,0,0,true));
        assertThrows(ArithmeticException.class,()->predictNormalized(binary(Double.MAX_VALUE,0,50,1,true),query(0),Mode.BEST_MATCH,.5,L,()->false));
    }
    @Test void numericCapacityAndCancellationCannotReturnPrefixes() {
        var m=binary(1,0,0,1,true);var q=query(1,2);
        var tiny=new Limits(10,10,10,10000,1);
        assertThrows(IllegalArgumentException.class,()->predictNormalized(m,q,Mode.BEST_MATCH,.5,tiny,()->false));
        assertThrows(CancellationException.class,()->predictNormalized(m,q,Mode.BEST_MATCH,.5,L,()->true));
    }
    @Test void majorityTiesUsePredictionCategoryOrderAndStrictPurity() {
        var labels=List.of("Zebra","Alpha","Zebra","Alpha");var clusters=List.of("1","1","1","1");
        var v=majorityVote(labels,clusters,.5,L,()->false);assertEquals(List.of("Alpha","Alpha","Alpha","Alpha"),v.labels());
        assertEquals(.5,v.groups().get(0).dominantFraction());
        assertEquals(List.of("Heterogeneous","Heterogeneous","Heterogeneous","Heterogeneous"),majorityVote(labels,clusters,Math.nextUp(.5),L,()->false).labels());
    }
    @Test void unicodeCategoryTiesUsePythonCodePoints() {
        var v=majorityVote(List.of("\uD83D\uDE00","\uE000"),List.of("cluster","cluster"),0,L,()->false);
        assertEquals(List.of("\uE000","\uE000"),v.labels());
    }
    @Test void votingPreservesCellOrderAndDoesNotReplaceProbabilities() {
        var p=predictNormalized(binary(1,0,0,1,true),query(0,1,2,3),Mode.BEST_MATCH,.5,L,()->false);double[] before=p.probabilities();
        var v=majorityVote(p.labels(),List.of("b","a","b","a"),0,L,()->false);
        assertEquals(List.of("b","a","b","a"),v.clusters());assertArrayEquals(before,p.probabilities());assertEquals(4,v.labels().size());
    }
    @Test void dotplotUsesAssignedClassConditionalMeanAndFallbackMaximum() {
        var p=predictNormalized(binary(1,0,0,1,true),query(0,1,2,3),Mode.BEST_MATCH,.5,L,()->false);
        var d=dotplot(p,List.of("Low","High","Heterogeneous","High"),List.of("r","r","s","s"),List.of("High","Heterogeneous","Low"),List.of("r","s"),L,()->false);
        assertEquals(List.of("r","s"),d.references());assertEquals(.5,d.fraction(0,0));assertEquals(p.probability(1,1),d.meanProbability(0,0));
        assertEquals(p.probability(2,1),d.meanProbability(1,1));assertEquals(0,d.meanProbability(1,0));assertEquals(p.probability(0,0),d.meanProbability(2,0));
    }
    @Test void dotplotReferenceOrderingRetainsStableCategoryTies() {
        var p=predictNormalized(binary(1,0,0,1,true),query(1,1,1,1),Mode.BEST_MATCH,.5,L,()->false);
        var d=dotplot(p,List.of("High","High","High","High"),List.of("a","b","a","b"),List.of("High"),List.of("b","a"),L,()->false);
        assertEquals(List.of("b","a"),d.references());assertEquals(1,d.fraction(0,0));
        assertThrows(IllegalArgumentException.class,()->dotplot(p,p.labels(),List.of("a","b","a","b"),List.of("Low","High"),List.of("a","b"),L,()->false));
    }
    @Test void originalModelAndQueryAreImmutableDuringPrediction() {
        double[][] co={{1}};double[] in={2};
        var m=new Model(Edition.CELLTYPIST_1_6_0,List.of("G"),List.of("Low","High"),co,new double[]{0},new double[]{0},new double[]{1},true,L);
        var q=new Query(List.of("one"),List.of("G"),in,L);co[0][0]=999;in[0]=999;
        var p=predictNormalized(m,q,Mode.BEST_MATCH,.5,L,()->false);assertEquals(2,p.margin(0,1));double[] exported=p.margins();exported[1]=999;assertEquals(2,p.margin(0,1));
    }
}
