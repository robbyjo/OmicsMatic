/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.embedding;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class UmapTransformTest {
    private static final double[][] REF = {{0},{3},{-6},{9},{18}};
    private static final double[][] MAP = {{3,1},{2,3},{7,4},{0,-1},{-7,1}};
    private static UmapTransform.Settings settings(int epochs, double connectivity) {
        return new UmapTransform.Settings(epochs,42,UmapLayout.curve(.1,1),1,5,1,connectivity);
    }

    @Test void identitySkipsNeighborSearchAndOwnsBothReturnedMatrices() {
        var result = UmapTransform.project(REF, MAP, REF, 3, "euclidean", settings(0,1));
        assertTrue(result.identity());
        assertEquals(0,result.epochs());
        assertEquals(0,result.neighbors().length);
        for (int i = 0; i < MAP.length; i++) assertArrayEquals(MAP[i],result.coordinates()[i]);
        result.coordinates()[0][0] = 0;
        assertEquals(3,result.initial()[0][0]);
        assertEquals(3,MAP[0][0]);
    }

    @Test void epochsDependOnQueryCountAndExplicitTrainingSchedule() {
        assertEquals(100,settings(0,1).epochs(10000));
        assertEquals(30,settings(0,1).epochs(10001));
        assertEquals(66,settings(200,1).epochs(7));
        assertThrows(IllegalArgumentException.class, () -> settings(2,1));
    }

    @Test void rankedAndDirectProjectAgreeAndTailIsFixedEvenWithEqualCounts() {
        double[][] queries = {{1},{3},{6.5},{.5},{16}};
        var setting = settings(45,1);
        double[][] before = java.util.Arrays.stream(MAP).map(double[]::clone).toArray(double[][]::new);
        var a = UmapTransform.project(REF, MAP, queries, 3, "euclidean", setting);
        int[][] indices = new int[5][3];
        double[][] distance = new double[5][3];
        for (int i = 0; i < 5; i++) for (int j = 0; j < 3; j++) {
            indices[i][j] = a.neighbors()[i*3+j];
            distance[i][j] = a.distances()[i*3+j];
        }
        var b = UmapTransform.ranked(MAP,indices,distance,setting);
        assertArrayEquals(b.weights(),a.weights());
        assertFalse(a.identity());
        for (int i = 0; i < 5; i++) {
            assertArrayEquals(a.coordinates()[i],b.coordinates()[i]);
            assertArrayEquals(before[i],MAP[i]);
        }
        indices[0][0] = indices[0][1];
        assertThrows(IllegalArgumentException.class, () -> UmapTransform.ranked(MAP,indices,distance,setting));
    }

    @Test void maximumMembershipUsesFirstReferenceColumnBeforePruning() {
        var result = UmapTransform.ranked(MAP,new int[][]{{3,2,4}},new double[][]{{1,2,9}},settings(3,3));
        assertEquals(2,result.rho()[0]);
        assertEquals(1,result.weights()[0]);
        assertEquals(1,result.weights()[1]);
        assertArrayEquals(MAP[2],result.initial()[0]);
        assertArrayEquals(MAP[2],result.coordinates()[0]);
    }

    @Test void cosineCanLeaveAQueryDisconnected() {
        var result = UmapTransform.project(new double[][]{{1},{2},{3},{4},{5}},MAP,
                new double[][]{{-1},{0}},3,"cosine",settings(9,1));
        assertEquals(1,result.isolated());
        assertTrue(Double.isNaN(result.coordinates()[0][0]));
        assertTrue(Double.isFinite(result.coordinates()[1][0]));
        assertEquals(0,result.weights()[0]);
        assertEquals(1,result.distances()[3]);
    }

    @Test void rejectInvalidRankedTablesAndCoordinates() {
        for (double[] bad : new double[][]{{2,1},{-1,2},{0,Double.NaN},{0,Double.POSITIVE_INFINITY}})
            assertThrows(IllegalArgumentException.class, () -> UmapTransform.ranked(MAP,
                    new int[][]{{0,1}},new double[][]{bad},settings(6,1)));
        assertThrows(IllegalArgumentException.class, () -> UmapTransform.project(REF, MAP,
                new double[][]{{Double.NaN}}, 3, "euclidean", settings(6,1)));
    }
}
