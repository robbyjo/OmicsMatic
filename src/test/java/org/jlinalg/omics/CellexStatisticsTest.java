/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import static org.junit.jupiter.api.Assertions.*;

import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.Test;

class CellexStatisticsTest {
    @Test void singleNumpyPermutationUsesTheCellOrderAndLeavesInputAlone() {
        int[] labels = {0,1,2,3,4,5,6,7,8,9,10,11};
        assertArrayEquals(new int[]{2,3,4,10,1,6,0,7,11,9,8,5}, CellexStatistics.permuteLabels(labels));
        assertEquals(3, labels[3]);
        assertArrayEquals(new int[]{1,1,0,0}, CellexStatistics.permuteLabels(new int[]{0,0,1,1}));
    }

    @Test void estimatesMatchTheReleasedFormulasAndRetainNullRankColumns() {
        // Three genes and four cells: (6,10,1,3), (3,5,3,5), (0.5,1.5,6,8).
        double[][] mean = {{8,2},{4,4},{1,7}};
        double[][] var = {{8,2},{2,2},{0.5,2}};
        int[][] nnz = {{2,2},{2,2},{2,2}};
        var orig = new CellexStatistics.Summary(mean,var,nnz,new int[]{2,2});
        var perm = new CellexStatistics.Summary(new double[][]{{2,8},{4,4},{7,1}},
                new double[][]{{2,8},{2,2},{2,0.5}},nnz,new int[]{2,2});
        var result = CellexStatistics.compute(orig, perm, new double[]{5,4,4}, new int[]{4,4,4}, false);
        assertEquals(List.of("det.esw","det.esw_null","det.pvals","det.esw_s",
                "ep.esw","ep.esw_null","ep.pvals","ep.esw_s","ges.esw","ges.esw_null","ges.pvals","ges.esw_s",
                "nsi.esw","nsi.esw_null","nsi.pvals","nsi.esw_s","esmu","essd"), List.copyOf(result.keySet()));
        assertArrayEquals(new double[]{7 / Math.sqrt(5),-2 / Math.sqrt(5)}, result.get("det.esw")[0],1e-15);
        assertArrayEquals(new double[]{4,0.25}, result.get("ges.esw")[0]);
        assertArrayEquals(new double[]{0.25,4}, result.get("ges.esw_null")[0]);
        assertEquals((8.0/13)/((8.0/13)+(2.0/13)+1e-12),result.get("ep.esw")[0][0],1e-15);
        assertArrayEquals(new double[]{1,0.5},result.get("nsi.esw")[0]);
        assertArrayEquals(new double[]{0,0},result.get("nsi.esw")[1]);
        assertArrayEquals(new double[]{0.5,1},result.get("nsi.esw")[2]);
        assertTrue(Double.isNaN(result.get("esmu")[0][0]));
        assertTrue(Double.isNaN(result.get("essd")[2][1]));
    }

    @Test void empiricalRightTailUsesAllTiedNullScoresAndRanksDivideByTheLargestAverageRank() {
        int genes=40;
        double[][] mean=new double[genes][2], variance=new double[genes][2];
        int[][] counts=new int[genes][2];
        int[] totals=new int[genes];
        double[] overall=new double[genes];
        for (int g=0;g<genes;g++) {
            Arrays.fill(mean[g],2);
            Arrays.fill(variance[g],1);
            Arrays.fill(counts[g],2);
            overall[g]=2;
            totals[g]=4;
        }
        var summary=new CellexStatistics.Summary(mean,variance,counts,new int[]{2,2});
        var result=CellexStatistics.compute(summary,summary,overall,totals,false);
        assertEquals(1.0-40.0/41,result.get("ep.pvals")[0][0]);
        assertEquals(1.0,result.get("ep.esw_s")[5][0]);
        assertEquals(1.0,result.get("det.esw_s")[5][1]);
        assertEquals(1.0,result.get("ges.esw_s")[5][0]);
        // No NSI score is positive when every fold change is one.
        assertTrue(Double.isNaN(result.get("nsi.esw_s")[5][0]));
        assertTrue(Double.isNaN(result.get("esmu")[5][0]));
    }

    @Test void varianceOfSingletonIsZeroedOnlyForTheDetCalculation() {
        var summary=new CellexStatistics.Summary(new double[][]{{1,2},{3,4}},
                new double[][]{{Double.NaN,4},{Double.NaN,1}},new int[][]{{1,2},{1,2}},new int[]{1,2});
        var result=CellexStatistics.compute(summary,summary,new double[]{5.0/3,11.0/3},new int[]{3,3},true);
        assertEquals((1-4.0/3)/(2*Math.sqrt(1.5)),result.get("det.esw")[0][0],1e-15);
        assertTrue(Double.isNaN(summary.variance()[0][0]));
        assertThrows(IllegalArgumentException.class,()->CellexStatistics.compute(summary,summary,new double[]{1,2},new int[]{2,3},true));
    }
}
