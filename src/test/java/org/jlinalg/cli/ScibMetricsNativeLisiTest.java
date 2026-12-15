/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScibMetricsNativeLisiTest {
    private static final int[] ROWS={0,3,6,9,12};
    private static final int[] COLS={0,3,2,1,3,0,2,3,0,3,0,1};
    private static final double[] DIST={0,10,8,0,8,2,0,2,8,0,10,8};
    private static final String[] LABELS={"L","L","R","R"}, BATCHES={"A","B","A","B"};

    @Test void includesStoredSelfAndUsesPositiveDegreeForNumberOfNeighbors() {
        var r=ScibMetricsNativeLisi.compute(ROWS,COLS,DIST,LABELS,BATCHES,1.3,true);
        assertEquals(2,r.usedNeighbors());
        assertEquals(1.3,r.effectivePerplexity());
        assertArrayEquals(new double[]{1.157452464,1,1,1.157452464},r.perCellLabel(),1e-5);
        assertArrayEquals(new double[]{1,1.157452464,1.157452464,1},r.perCellBatch(),1e-5);
        assertEquals(.921273708,r.clisi(),1e-5);
        assertEquals(.078726292,r.ilisi(),1e-5);
    }

    @Test void smallDefaultNeighborhoodRetainsOriginalNegativeSimpsonSentinel() {
        var r=ScibMetricsNativeLisi.compute(ROWS,COLS,DIST,LABELS,BATCHES,null,true);
        assertEquals(0,r.effectivePerplexity());
        assertArrayEquals(new double[]{-1,-1,-1,-1},r.perCellLabel());
        assertEquals(3,r.clisi());
        assertEquals(-2,r.ilisi());
    }

    @Test void highDistancesReproduceCpuXlaFlushingOfSubnormalExponentials() {
        int n = 90, k = n - 1;
        int[] offsets = new int[n + 1], indices = new int[n * k];
        double[] distances = new double[n * k];
        String[] labels = new String[n];
        for (int i = 0; i < n; i++) {
            offsets[i] = i * k;
            labels[i] = i % 5 == 0 ? "a" : Integer.toString(i % 7);
            for (int j = 0; j < k; j++) {
                indices[i * k + j] = j < i ? j : j + 1;
                distances[i * k + j] = (float) (518 + (j * j % 101) * .041);
            }
        }
        offsets[n] = n * k;
        var result = ScibMetricsNativeLisi.compute(offsets, indices, distances, labels, labels, null, false);
        assertArrayEquals(new double[]{7.281604767, 7.007544518, 6.992694855, 6.869912624},
                java.util.Arrays.copyOf(result.perCellLabel(), 4), 2e-5);
    }

    @Test void scalingWithASingleCategoryPreservesOriginalNonfiniteOutcome() {
        String[] one={"x","x","x","x"};
        var r=ScibMetricsNativeLisi.compute(ROWS,COLS,DIST,one,one,1.3,true);
        assertTrue(Double.isNaN(r.clisi()));
        assertTrue(Double.isNaN(r.ilisi()));
    }

    @Test void invalidOrEmptyNeighborRowsFailClearly() {
        assertThrows(IllegalArgumentException.class,()->ScibMetricsNativeLisi.compute(
            new int[]{0,2,3},new int[]{0,1,0},new double[]{1,2,1},new String[]{"a","a"},new String[]{"b","b"},null,true));
        assertThrows(IllegalArgumentException.class,()->ScibMetricsNativeLisi.compute(
            new int[]{0,1,2},new int[]{0,1},new double[]{0,0},new String[]{"a","a"},new String[]{"b","b"},null,true));
        assertThrows(IllegalArgumentException.class,()->ScibMetricsNativeLisi.compute(
            new int[]{0,1,1},new int[]{0},new double[]{1},new String[]{"a","a"},new String[]{"b","b"},null,true));
    }

    @Test void explicitStructuralZerosSurviveOnlyInRequestedReaderMode(@TempDir Path dir) throws Exception {
        Path file=dir.resolve("knn.mtx");
        Files.writeString(file, "%%MatrixMarket matrix coordinate real general\n2 2 4\n1 1 0\n1 2 2\n2 1 4\n2 1 -4\n");
        var old=MilopyMatrix.read(file,2,2);
        var graph=MilopyMatrix.read(file,2,2,true);
        assertArrayEquals(new int[]{0,1,1},old.offsets());
        assertArrayEquals(new int[]{0,2,3},graph.offsets());
        assertArrayEquals(new int[]{0,1,0},graph.indices());
        assertArrayEquals(new double[]{0,2,0},graph.values());
    }
}
