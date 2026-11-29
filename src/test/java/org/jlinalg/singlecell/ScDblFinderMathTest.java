package org.jlinalg.singlecell;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.ScDblFinderMath.*;

class ScDblFinderMathTest {
    @Test void artificialAndObservedDiagnosticsUseTheirDifferentDenominators() {
        boolean[] real = {true, false, true, false};
        double[] scores = {.5, .25, .25, .75};
        assertEquals(.25, falseNegativeRate(real, scores, .5, .5));
        assertEquals(0, falseNegativeRate(real, scores, .5, 2));
        assertEquals(.5, falseDiscoveryRate(real, scores, .5));
        assertEquals(.5, falsePositiveRate(real, scores, .5));
        assertEquals(1.0 / 3, falseDiscoveryRate(real, new double[]{.5,.5,.25,.75}, .5));
        assertArrayEquals(new boolean[]{false,false,false,true},
            originalDoubletCalls(new double[]{.5,.5,.25,.75},new double[]{.5,.5,.5,.5}));
    }

    @Test void undefinedSourceDenominatorsAreRefusedAndOriginalEmptyZerosRemain() {
        assertThrows(ArithmeticException.class, () -> falseNegativeRate(new boolean[]{true}, new double[]{.4}, .5, 0));
        assertThrows(ArithmeticException.class, () -> falsePositiveRate(new boolean[]{false}, new double[]{.4}, .5));
        assertThrows(ArithmeticException.class, () -> falseNegativeRate(new boolean[0], new double[0], .5, 0));
        assertEquals(0, falseDiscoveryRate(new boolean[0], new double[0], .5));
        assertEquals(0, falsePositiveRate(new boolean[0], new double[0], .5));
        assertEquals(0, falseDiscoveryRate(new boolean[]{true}, new double[]{.1}, .5));
    }

    @Test void expectedCountDeviationRetainsPlusOneAndRangeSemantics() {
        boolean[] real = {true,true,true,false};
        double[] scores = {.5,.6,.9,.9};
        assertEquals(0, expectedDeviation(real, scores, new double[]{1,5}, .5));
        assertEquals(1, expectedDeviation(real, scores, new double[]{1}, .5));
        assertEquals(0, expectedDeviation(real, scores, new double[]{3}, .5));
        assertEquals(1.0 / 3, expectedDeviation(real, scores, new double[]{1,2}, .5));
    }

    @Test void defaultNeighborhoodsKeepTheUpstreamSmallPopulationBehavior() {
        assertArrayEquals(new int[]{3,10,15,20,25}, neighborCounts(2, null));
        assertArrayEquals(new int[]{3,10,15,20,25}, neighborCounts(0, null));
        assertArrayEquals(new int[]{1,1}, neighborCounts(2, new int[]{25,1,1,3}));
        assertArrayEquals(new int[]{3,10,15,20,25,50}, neighborCounts(5000, null));
        assertArrayEquals(new int[]{3,10,15,20,25,50,420}, neighborCounts(351737, null));
        assertArrayEquals(new int[0], neighborCounts(0, new int[0]));
    }

    @Test void pairExpectationsPreserveSourceSingleClusterAndPairOrdering() {
        var pairs = expectedDoublets(new long[]{2,3}, .1, .008, false, 3);
        assertEquals(3, pairs.size());
        assertEquals(0, pairs.get(0).first()); assertEquals(0, pairs.get(0).second());
        assertEquals(.08, pairs.get(0).expected(), 1e-15);
        assertEquals(0, pairs.get(1).first()); assertEquals(1, pairs.get(1).second());
        assertEquals(.24, pairs.get(1).expected(), 1e-15);
        assertEquals(1, pairs.get(2).first()); assertEquals(1, pairs.get(2).second());
        assertEquals(.18, pairs.get(2).expected(), 1e-15);
        assertEquals(.52, homotypicProportion(new long[]{2,3}, 4), 1e-15);
        assertEquals(2, expectedDoublets(new long[]{10}, .2, .008, true, 1).get(0).expected());
        assertEquals(1, expectedDoublets(new long[]{2,3}, .1, .008, true, 1).size());
    }

    @Test void originalUncappedDefaultRateAndSampleWeightingAreExplicit() {
        assertTrue(expectedDoublets(new long[]{150000,201737}, null, .008, true, 1).get(0).expected() > 351737);
        assertEquals(.00656, globalDoubletRate(new long[]{100,900}, null, .008), 1e-16);
        assertEquals(.181, globalDoubletRate(new long[]{100,900}, new double[]{.01,.2}, .008), 1e-16);
        assertEquals(.05, globalDoubletRate(new long[]{0,0}, new double[]{.05}, .008));
        assertNotEquals(.008, globalDoubletRate(new long[]{100,900}, null, .008));
    }

    @Test void completePopulationAndProductCapsNeverReturnSubsets() {
        assertThrows(IllegalArgumentException.class, () -> expectedDoublets(new long[]{2,3}, .1,.008,false,2));
        assertThrows(IllegalArgumentException.class, () -> homotypicProportion(new long[]{2,3},3));
        assertThrows(IllegalArgumentException.class, () -> expectedDoublets(new long[]{2,0}, .1,.008,false,3));
        assertThrows(IllegalArgumentException.class, () -> expectedDoublets(new long[]{Integer.MAX_VALUE,1}, .1,.008,false,3));
        assertThrows(IllegalArgumentException.class, () -> globalDoubletRate(new long[]{1,2,3},new double[]{.1,.2},.008));
        assertThrows(ArithmeticException.class, () -> globalDoubletRate(new long[]{0,0},null,.008));
    }

    @Test void literalPaperThresholdsKeepTheirDifferentEqualityRules() {
        double[] scores = {.299999,.3,.5,.500001};
        double[] before = scores.clone();
        assertArrayEquals(new boolean[]{true,false,false,false},keptByDeclaredScore(scores,.3,ScoreCriterion.KEEP_BELOW));
        assertArrayEquals(new boolean[]{true,true,true,false},keptByDeclaredScore(scores,.5,ScoreCriterion.EXCLUDE_ABOVE));
        assertArrayEquals(before,scores);
    }

    @Test void nonfiniteOrMisalignedScoresAreRefusedWithoutRepair() {
        assertThrows(ArithmeticException.class, () -> falseDiscoveryRate(new boolean[]{true},new double[]{Double.NaN},.5));
        assertThrows(ArithmeticException.class, () -> keptByDeclaredScore(new double[]{Double.POSITIVE_INFINITY},.5,ScoreCriterion.EXCLUDE_ABOVE));
        assertThrows(IllegalArgumentException.class, () -> falsePositiveRate(new boolean[1],new double[0],.5));
        assertThrows(IllegalArgumentException.class, () -> neighborCounts(10,new int[]{0}));
    }
}
