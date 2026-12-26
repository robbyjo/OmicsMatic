/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class SeuratPcaTest {
    private static final double EPS = 1e-11;

    // Orthogonal variable columns. The first has a nonzero mean, as after upper clipping.
    private static double[][] layer() {
        return new double[][]{{4,42,2,1}, {4,42,-2,-1}, {-2,42,2,-1}, {-2,42,-2,1}};
    }

    @Test void centeredScoresAndLoadingsFollowRequestedOrder() {
        double[][] x = layer();
        int[] components = {3,1};
        var p = SeuratPca.fit(x, components, true);
        assertArrayEquals(new int[]{0,2,3}, p.retained());
        assertArrayEquals(new double[]{1,0,0}, p.means(), EPS);
        assertArrayEquals(new double[]{2/Math.sqrt(3),6/Math.sqrt(3)}, p.stdev(), EPS);
        assertEquals(56.0/3, p.totalVariance(), EPS);
        assertEquals(3, p.loadings().length);
        assertEquals(2, p.loadings()[0].length);
        assertEquals(1, Math.abs(p.loadings()[2][0]), EPS);
        assertEquals(1, Math.abs(p.loadings()[0][1]), EPS);
        for (int i = 0; i < x.length; i++) {
            assertEquals(2, p.scores()[i].length);
            assertEquals(x[i][3], p.scores()[i][0] * p.loadings()[2][0], EPS);
            assertEquals(x[i][0]-1, p.scores()[i][1] * p.loadings()[0][1], EPS);
            assertArrayEquals(layer()[i], x[i], 0);
        }
        assertArrayEquals(new int[]{3,1}, components);
    }

    @Test void uncenteredRetainsMeanAndUsesCenteredTotalVariance() {
        double[][] x = layer();
        var p = SeuratPca.fit(x, new int[]{1,2,3}, false);
        assertArrayEquals(new double[]{1,0,0}, p.means(), EPS);
        assertArrayEquals(new double[]{Math.sqrt(40.0/3),4/Math.sqrt(3),2/Math.sqrt(3)}, p.stdev(), EPS);
        assertEquals(56.0/3, p.totalVariance(), EPS);
        reconstruct(x,p,false);
    }

    @Test void wideLayerCanBeReconstructedWithoutChangingInput() {
        double[][] x = {{1,1,0,0}, {-1,-1,1,2}, {0,0,-1,-2}};
        var p = SeuratPca.fit(x, new int[]{1,2}, true);
        reconstruct(x,p,true);
        assertArrayEquals(new double[]{-1,-1,1,2}, x[1], 0);
    }

    private static void reconstruct(double[][] x, SeuratPca.Result p, boolean centered) {
        assertEquals(x.length, p.scores().length);
        for (int i = 0; i < x.length; i++) {
            for (int j = 0; j < p.retained().length; j++) {
                double value = centered ? p.means()[j] : 0;
                for (int d = 0; d < p.stdev().length; d++)
                    value += p.scores()[i][d] * p.loadings()[j][d];
                assertEquals(x[i][p.retained()[j]], value, EPS);
            }
        }
    }

    @Test void tiedBlockMustBeSelectedTogether() {
        double[][] data = {{1,0}, {-1,0}, {0,1}, {0,-1}};
        var failure = assertThrows(IllegalArgumentException.class,
                () -> SeuratPca.fit(data, new int[]{2}, true));
        assertTrue(failure.getMessage().contains("tied"));
        reconstruct(data, SeuratPca.fit(data,new int[]{1,2},true), true);
    }

    @Test void numericalRankAndVariableFeatureCountAreSeparateChecks() {
        double[][] rankOne = {{1,2},{2,4},{3,6},{4,8}};
        var failure = assertThrows(IllegalArgumentException.class,
                () -> SeuratPca.fit(rankOne, new int[]{2}, true));
        assertTrue(failure.getMessage().contains("rank"));
        assertThrows(IllegalArgumentException.class,
                () -> SeuratPca.fit(new double[][]{{1,2},{1,3},{1,4}}, new int[]{2}, true));
        assertThrows(IllegalArgumentException.class,
                () -> SeuratPca.fit(new double[][]{{5},{5}}, new int[]{1}, false));
    }

    @Test void rejectsInvalidComponentsAndInput() {
        for (int[] components : new int[][]{null, {}, {0}, {-1}, {1,1}, {4}, {Integer.MAX_VALUE}})
            assertThrows(IllegalArgumentException.class, () -> SeuratPca.fit(layer(),components,true));
        for (double[][] x : new double[][][]{null, {}, {null,{2}}, {{1}}, {{},{}},
                {{1},null}, {{1},{1,2}}, {{1},{Double.NaN}}, {{1},{Double.NEGATIVE_INFINITY}},
                {{Double.MAX_VALUE},{-Double.MAX_VALUE}}, {{0},{Double.MIN_VALUE}}})
            assertThrows(IllegalArgumentException.class, () -> SeuratPca.fit(x,new int[]{1},true));
        assertThrows(IllegalArgumentException.class,
                () -> SeuratPca.fit(new double[][]{{1e154},{1.1e154}},new int[]{1},false));
    }
}
