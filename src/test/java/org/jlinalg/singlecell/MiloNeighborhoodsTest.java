package org.jlinalg.singlecell;
import java.util.*;
import java.util.concurrent.CancellationException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.MiloNeighborhoods.*;

class MiloNeighborhoodsTest {
    static final Limits L=Limits.defaults();
    static Neighborhoods n(){return new Neighborhoods(List.of("c1","c2","c3","c4"),List.of("3","1","4"),new int[][]{{2,0,1},{1,0},{3}},L);}
    @Test void closedNeighbourhoodsIncludeTheOriginalIndexAndKeepIndexOrder(){
        var n=fromUndirectedGraph(List.of("a","b","c","d"),new int[][]{{1},{0,2},{1},{}},new int[]{1,3},L,()->false);
        assertEquals(List.of("2","4"),n.names());assertArrayEquals(new int[]{0,1,2},n.members(0));assertArrayEquals(new int[]{3},n.members(1));
    }
    @Test void noGraphDirectionDuplicateOrIdentifierRepair(){
        assertThrows(IllegalArgumentException.class,()->fromUndirectedGraph(List.of("a","b"),new int[][]{{1},{}},new int[]{0},L,()->false));
        assertThrows(IllegalArgumentException.class,()->new Neighborhoods(List.of("a","b"),List.of("x"),new int[][]{{1,1}},L));
        assertThrows(IllegalArgumentException.class,()->new Neighborhoods(List.of("a","a"),List.of("x"),new int[][]{{0}},L));
    }
    @Test void characterSamplesUseFirstOccurrenceAndCountsUseOrdinalRows(){
        var c=countCells(n(),new Labels(List.of("z","a","z","b"),null,L),L,()->false);
        assertEquals(List.of("z","a","b"),c.samples());assertEquals(List.of("1","2","3"),c.neighborhoods());assertEquals(List.of("3","1","4"),c.indexCells());assertEquals(2,c.value(0,0));assertEquals(1,c.value(1,1));assertEquals(1,c.value(2,2));
    }
    @Test void factorSamplesRetainUnusedLevelsAndPositionalRows(){
        var c=countCells(n(),new Labels(List.of("z","a","z","b"),List.of("unused","b","a","z"),L),L,()->false);
        assertEquals(0,c.value(0,0));assertEquals(2,c.value(0,3));assertEquals(1,c.value(2,1));assertEquals(4,c.samples().size());
    }
    @Test void annotationTieFollowsExplicitFactorOrderWithoutThreshold(){
        var a=annotate(n(),new Labels(List.of("z","a","z","b"),List.of("a","z","b","unused"),L),L,()->false);
        assertEquals(List.of("z","a","b"),a.labels());assertEquals(2.0/3,a.fraction(0));assertEquals(.5,a.fraction(1));
        var b=annotate(n(),new Labels(List.of("z","a","z","b"),null,L),L,()->false);assertEquals("z",b.labels().get(1));
    }
    @Test void completeExpressionMeansUseAllOverlappingMembers(){
        var m=meanExpression(n(),List.of("G1","G2"),new double[]{1,3,8,4,-2,0,5,7},L,()->false);
        assertEquals(4,m.mean(0,0));assertEquals(2,m.mean(0,1));assertEquals(1,m.mean(1,0));assertEquals(7,m.mean(1,2));assertEquals(List.of("3","1","4"),m.neighborhoods());
    }
    @Test void overlapCountsPairwiseMultiplicitiesAndExcludesSelf(){
        assertArrayEquals(new double[]{2,2,0},graphOverlapConnectivity(n(),L,()->false));
    }
    @Test void kDistanceExcludesAllZeroDistancesAndNeverRepairsDuplicatePoints(){
        var all=new Neighborhoods(List.of("a","b","c","d"),List.of("1"),new int[][]{{0,1,2,3}},L);double[] x={0,0,2,5};
        assertArrayEquals(new double[]{5},distanceConnectivity(all,x,1,new int[]{0},Weighting.K_DISTANCE,2,L,()->false));
        assertThrows(ArithmeticException.class,()->distanceConnectivity(all,x,1,new int[]{0},Weighting.K_DISTANCE,3,L,()->false));
    }
    @Test void maxMeansWholeLocalMatrixAndNeighbourDistanceExcludesTheDiagonal(){
        var all=new Neighborhoods(List.of("a","b","c"),List.of("2"),new int[][]{{0,1,2}},L);double[] x={-2,0,3};
        assertArrayEquals(new double[]{5},distanceConnectivity(all,x,1,new int[]{1},Weighting.MAX,1,L,()->false));
        assertArrayEquals(new double[]{10.0/3},distanceConnectivity(all,x,1,new int[]{1},Weighting.NEIGHBOUR_DISTANCE,1,L,()->false));
    }
    @Test void densityWeightedFdrOrdersRawPvaluesInsteadOfDividingByWeights(){
        var f=spatialFdr(Edition.MILOR_1_8_1,new double[]{.02,.01,.2},new double[]{10,1,1},L,()->false);
        assertArrayEquals(new double[]{.02*2.1/1.1,.021,.2},f.adjusted(),1e-15);
    }
    @Test void sourceZeroOrTinyConnectivityInfiniteReciprocalRuleIsExplicit(){
        var f=spatialFdr(Edition.MILOR_2_0_0,new double[]{.01,.5},new double[]{0,Double.MIN_VALUE},L,()->false);
        assertArrayEquals(new double[]{1,1},f.weights());assertArrayEquals(new double[]{.02,.5},f.adjusted());assertEquals(2,f.warnings().get(0).affected());
    }
    @Test void nonfiniteSourceArithmeticCannotReturnRepairedFiniteResults(){
        assertThrows(IllegalArgumentException.class,()->spatialFdr(Edition.MILOR_1_8_1,new double[]{Double.NaN},new double[]{1},L,()->false));
        assertThrows(IllegalArgumentException.class,()->spatialFdr(Edition.MILOR_2_0_0,new double[]{1.01},new double[]{1},L,()->false));
        assertThrows(ArithmeticException.class,()->spatialFdr(Edition.MILOR_2_0_0,new double[]{.5,.6},new double[]{1e-308,1e-308},L,()->false));
    }
    @Test void emptySourceNeighbourhoodKeepsZeroCountsButWithholdsNonfiniteAnnotation(){
        var empty=new Neighborhoods(List.of("one"),List.of("1"),new int[][]{{}},L);var labels=new Labels(List.of("A"),null,L);
        assertEquals(0,countCells(empty,labels,L,()->false).value(0,0));assertThrows(ArithmeticException.class,()->annotate(empty,labels,L,()->false));
    }
    @Test void capacityCancellationAndCallerCopiesDoNotYieldPrefixes(){
        var n=n();int[] borrowed=n.members(0);borrowed[0]=3;assertArrayEquals(new int[]{0,1,2},n.members(0));
        var tiny=new Limits(1,1,1,1,8,1);assertThrows(IllegalArgumentException.class,()->countCells(n,new Labels(List.of("a","a","a","a"),null,L),tiny,()->false));
        assertThrows(CancellationException.class,()->graphOverlapConnectivity(n,L,()->true));
    }
}
