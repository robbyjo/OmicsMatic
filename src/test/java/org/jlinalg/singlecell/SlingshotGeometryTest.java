package org.jlinalg.singlecell;
import java.util.*;
import java.util.concurrent.CancellationException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.singlecell.SlingshotGeometry.*;

class SlingshotGeometryTest {
    static final Limits L=Limits.defaults();
    @Test void hardLabelsUseFirstOccurrenceAndKeepUnclusteredCells(){
        var m=hardLabels(List.of("b","a","-1","b"),L);assertEquals(List.of("b","a"),m.clusters());assertArrayEquals(new double[]{1,0,0,1,0,0,1,0},m.weights());
    }
    @Test void originalGlobalNormalizationDoesNotRepairZeroRows(){
        assertArrayEquals(new double[]{.5,.5,.2,.8},originalGlobalRowNormalization(new double[]{1,1,.1,.4},2,2,L));
        assertThrows(ArithmeticException.class,()->originalGlobalRowNormalization(new double[]{1,1,0,0},2,2,L));
        assertArrayEquals(new double[]{.1,.2,0,0},originalGlobalRowNormalization(new double[]{.1,.2,0,0},2,2,L));
    }
    @Test void mstAndCurveCentersUseDifferentSoftWeightNormalizations(){
        var m=new Membership(4,List.of("a","b"),new double[]{.5,0,.25,.25,0,.5,.5,.5},L);
        var g=geometry(new double[]{0,2,6,10},1,m,Distance.SIMPLE,L,()->false);
        // MST normalized columns: [1,.5,0,.5] and [0,.5,1,.5].
        assertArrayEquals(new double[]{3,6},g.mstCenters(),1e-14);
        // Curve raw columns: [.5,.25,0,.5] and [0,.25,.5,.5].
        assertArrayEquals(new double[]{4.4,6.8},g.curveCenters(),1e-14);
        assertArrayEquals(new int[]{0,1,2,3},g.assignedCells());
    }
    @Test void fullAndDiagonalCovarianceMatchIndependentSquareExample(){
        var m=hardLabels(List.of("a","a","a","a","b","b","b","b"),L);
        double[] x={0,0,2,0,0,2,2,2,5,4,7,4,5,6,7,6};
        for(var mode:List.of(Distance.SCALED_DIAG,Distance.SCALED_FULL)){
            var g=geometry(x,2,m,mode,L,()->false);
            assertArrayEquals(new double[]{1,1,6,5},g.mstCenters());
            assertArrayEquals(new double[]{4.0/3,0,0,4.0/3,4.0/3,0,0,4.0/3},g.covariances(),1e-14);
            assertEquals(Math.sqrt(41.0/(8.0/3)),g.distances()[1],1e-14);
        }
    }
    @Test void positiveDistanceFloorPreservesCoincidentClustersExplicitly(){
        var m=hardLabels(List.of("a","b","c"),L);var g=geometry(new double[]{0,0,4},1,m,Distance.SIMPLE,L,()->false);
        assertEquals(0,g.rawDistances()[1]);assertEquals(4e-6,g.distances()[1]);assertEquals(4e-6,g.positiveDistanceFloor());
        assertThrows(ArithmeticException.class,()->geometry(new double[]{0,0,0},1,m,Distance.SIMPLE,L,()->false));
    }
    @Test void singleClusterMstUsesAllCellsButCurveCenterUsesAssignedWeights(){
        var m=hardLabels(List.of("a","a","-1"),L);var g=geometry(new double[]{0,2,10},1,m,Distance.SIMPLE,L,()->false);
        assertArrayEquals(new double[]{4},g.mstCenters());assertArrayEquals(new double[]{1},g.curveCenters());assertArrayEquals(new int[]{0,1},g.assignedCells());
    }
    @Test void overlappingLineageWeightsAreNotProbabilities(){
        var m=hardLabels(List.of("root","left","right"),L);double[] w=lineageWeights(m,List.of(List.of("root","left"),List.of("root","right")),L,()->false);
        assertArrayEquals(new double[]{1,1,1,0,0,1},w);assertEquals(2,w[0]+w[1]);
        assertThrows(IllegalArgumentException.class,()->lineageWeights(m,List.of(List.of("root","absent")),L,()->false));
    }
    @Test void defaultMissingPseudotimesHaveASeparateStructuralMask(){
        var a=assignments(new double[]{0,3,5,8},new double[]{1,0,.5,1},2,2,L);assertEquals(BitSet.valueOf(new long[]{2}),a.missing());assertArrayEquals(new double[]{0,3,5,8},a.rawPseudotimes());
        a.missing().clear();assertTrue(a.missing().get(1));
        assertThrows(IllegalArgumentException.class,()->assignments(new double[]{0,Double.NaN},new double[]{1,0},1,2,L));
    }
    @Test void convergenceUsesOriginalWeightedMaskAndRelativeRule(){
        assertEquals(7,objective(new double[]{2,100,5},new double[]{.01,0,1}));assertTrue(originalStopRule(100,100.1,.001));assertFalse(originalStopRule(100,100.10001,.001));
        assertTrue(originalStopRule(0,0,.001));assertFalse(originalStopRule(0,Double.MIN_VALUE,.001));assertThrows(IllegalArgumentException.class,()->originalStopRule(1,Double.NaN,.001));
    }
    @Test void globalRankNormalizerCannotHideAnUnassignedZeroMassRow(){
        assertEquals(2,rankNormalizer(new double[]{1,1,.5,0},2,2,L));
        assertThrows(ArithmeticException.class,()->rankNormalizer(new double[]{1,1,0,0},2,2,L));
        assertThrows(IllegalArgumentException.class,()->rankNormalizer(new double[]{1,0,Double.NaN,1},2,2,L));
    }
    @Test void noSingularityRegularizationIdentifierRepairOrInputMutation(){
        var m=hardLabels(List.of("a","a","b","b"),L);double[] x={0,0,1,1,4,4,5,5};double[] original=x.clone();
        assertThrows(ArithmeticException.class,()->geometry(x,2,m,Distance.SCALED_FULL,L,()->false));assertArrayEquals(original,x);
        assertThrows(IllegalArgumentException.class,()->new Membership(1,List.of("x","x"),new double[]{.5,.5},L));
        assertThrows(IllegalArgumentException.class,()->new Membership(1,List.of("x"),new double[]{Double.NaN},L));
    }
    @Test void capacityAndCancellationNeverReturnAnInputSubset(){
        var m=hardLabels(List.of("a","b","c"),L);assertThrows(IllegalArgumentException.class,()->geometry(new double[]{0,1,2},1,m,Distance.SIMPLE,new Limits(3,3,1,10000,1),()->false));
        assertThrows(CancellationException.class,()->geometry(new double[]{0,1,2},1,m,Distance.SIMPLE,L,()->true));
        double[] w=m.weights();w[0]=0;assertEquals(1,m.weights()[0]);
    }
}
