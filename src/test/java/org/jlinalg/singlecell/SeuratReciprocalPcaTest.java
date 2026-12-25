/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.util.Random;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class SeuratReciprocalPcaTest {
    @Test void scalingUsesSampleSdAndClipsOnlyUpperTail() {
        double[][] x = new double[121][2];
        for (int i=1;i<x.length;i++) x[i][1] = 1;
        x[0][0] = 1;
        double[][] z = SeuratIntegration.scale(x,new int[]{1,0});
        assertArrayEquals(new double[]{-120.0/11,10},z[0],1e-12);
        assertArrayEquals(new double[]{1.0/11,-1.0/11},z[1],1e-12);
    }

    @Test void retainedComponentsReproduceEuclideanDistancesAfterScaling() {
        Random rng = new Random(103);
        double[][] ref = data(rng,46), q = data(rng,39);
        for (boolean l2 : new boolean[]{true,false}) {
            var result = SeuratIntegration.discover(ref,q,new int[]{1,2,0,3},3,5,9,l2);
            assertArrayEquals(new int[]{1,2,0},result.features());
            assertTrue(result.anchors().length>0);
            double[][] scaled = SeuratIntegration.scale(q,result.features());
            for (int i=1;i<q.length;i++)
                assertEquals(squared(scaled,i),squared(result.queryScores(),i),1e-12);
        }
    }

    private static double squared(double[][] z,int i) {
        double s = 0;
        for (int j=0;j<z[0].length;j++) s += Math.pow(z[i][j]-z[0][j],2);
        return s;
    }

    private static double[][] data(Random rng,int n) {
        double[][] x = new double[n][4];
        for (double[] row : x)
            for (int j=0;j<3;j++) row[j] = rng.nextDouble();
        return x;
    }

    @Test void rejectInvalidFeatureSelectionAndRankDeficiency() {
        double[][] x = {{1,1,0},{1,2,0},{1,3,0},{1,4,0}};
        for (int[] bad : new int[][]{{1,1},{3},{-1},{0,2},{}})
            assertThrows(IllegalArgumentException.class,()->SeuratIntegration.discover(x,x,bad,1,1,2,true));
        for (double[] row : x) row[0] = 3*row[1];
        assertThrows(IllegalArgumentException.class,
                ()->SeuratIntegration.discover(x,x,new int[]{0,1},2,1,2,true));
    }

    @Test void rejectPcaCutoffThroughRepeatedSingularValue() {
        double[][] x = {{1,0},{1,2},{0,1},{2,1}};
        var ex = assertThrows(IllegalArgumentException.class,
                ()->SeuratIntegration.discover(x,x,new int[]{0,1},1,1,2,true));
        assertTrue(ex.getMessage().contains("tied"));
    }
}
