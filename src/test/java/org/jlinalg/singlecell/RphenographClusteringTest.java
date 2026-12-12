/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import static org.junit.jupiter.api.Assertions.*;
import java.util.Arrays;
import org.junit.jupiter.api.Test;

class RphenographClusteringTest {
    @Test void coincidentCellsRetainOriginalRannTiesLoopsAndSeededMembership() {
        // Expected outputs from the original 12-cell duplicate case in the repository's 0.99.1 control bank.
        double[][] cells = new double[12][3];
        for (double[] cell : cells) { cell[1] = 1; cell[2] = 2; }
        var result = RphenographClustering.cluster(cells, 4, 20161231, 1, "2.0.3");
        for (int i = 0; i < cells.length; i++) {
            assertArrayEquals(new int[]{11,10,9,8}, Arrays.copyOfRange(result.neighbors(), 4*i, 4*i+4));
        }
        assertArrayEquals(new int[]{1,2,3,4,2,4,3,3,1,2,4,1}, result.membership());
        assertEquals(48, result.coefficients().positiveRows());
        assertEquals(0.5, result.coefficients().weight(0));
        assertEquals(0, result.modularity(), 1e-14);
    }

    @Test void defaultIgraph231SwapsTwoPositionsPerPass() {
        // Direct Rphenograph 0.99.1, igraph 2.3.1, RANN 2.6.2, R 4.6.2, same input and seed as 2.0.3 above.
        double[][] cells = new double[12][3];
        for (double[] cell : cells) { cell[1] = 1; cell[2] = 2; }
        var result = RphenographClustering.cluster(cells, 4, 20161231);
        assertArrayEquals(new int[]{1,2,3,4,1,2,4,3,1,2,4,3}, result.membership());
        assertEquals(48, result.coefficients().positiveRows());
        assertEquals(0, result.modularity(), 1e-14);
    }

    @Test void parallelQueriesPreserveOrderedRanksEdgesAndSeededClusters() {
        double[][] cells = new double[67][4];
        for (int i = 0; i < cells.length; i++) {
            int v = i / 2;
            cells[i] = new double[]{v % 4, v % 7, v % 9, v % 11};
        }
        var serial = RphenographClustering.cluster(cells, 8, 2);
        var parallel = RphenographClustering.cluster(cells, 8, 2, 3);
        assertArrayEquals(serial.neighbors(), parallel.neighbors());
        assertArrayEquals(serial.membership(), parallel.membership());
        assertEquals(serial.modularity(), parallel.modularity());
        var a = serial.coefficients();
        var b = parallel.coefficients();
        assertEquals(a.positiveRows(), b.positiveRows());
        for (int i = 0; i < a.positiveRows(); i++) {
            assertEquals(a.fromOneBased(i), b.fromOneBased(i));
            assertEquals(a.toOneBased(i), b.toOneBased(i));
            assertEquals(a.weight(i), b.weight(i));
        }
    }

    @Test void rejectsSourceDimensionDropAndEmptyGraph() {
        double[][] square = {{0,0},{0,1},{1,0},{1,1}};
        assertThrows(IllegalArgumentException.class, () -> RphenographClustering.cluster(square, 1, 1));
        assertThrows(IllegalArgumentException.class, () -> RphenographClustering.cluster(square, 2, 1));
        assertThrows(IllegalArgumentException.class, () -> RphenographClustering.cluster(square, 3, 1));
    }
}
