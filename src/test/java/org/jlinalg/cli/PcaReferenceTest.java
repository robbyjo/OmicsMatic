/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class PcaReferenceTest {
    private static final double EPS = 1e-11;

    private static void verify(double[][] x, PcaReference.Model model, boolean fullRank) {
        int n = x.length, p = x[0].length, k = model.singular().length;
        assertEquals(n, model.scores().length);
        assertEquals(p, model.loadings().length);
        double ss = 0;
        for (int i = 0; i < n; i++) {
            double[] projection = new double[k];
            for (int j = 0; j < p; j++) {
                double z = (x[i][j] - model.center()[j]) / model.scale()[j];
                ss += z * z;
                double reconstructed = 0;
                for (int c = 0; c < k; c++) {
                    projection[c] += z * model.loadings()[j][c];
                    reconstructed += model.scores()[i][c] * model.loadings()[j][c];
                }
                if (fullRank) assertEquals(z, reconstructed, EPS);
            }
            assertArrayEquals(projection, model.scores()[i], EPS);
        }
        assertEquals(ss, model.totalSS(), EPS);
        for (int c = 0; c < k; c++) {
            assertTrue(model.singular()[c] > 0);
            if (c > 0) assertTrue(model.singular()[c - 1] >= model.singular()[c]);
            double pivot = 0;
            for (double[] row : model.loadings()) if (Math.abs(row[c]) > Math.abs(pivot)) pivot = row[c];
            assertTrue(pivot > 0);
            for (int b = 0; b <= c; b++) {
                double gram = 0, scores = 0;
                for (double[] row : model.loadings()) gram += row[c] * row[b];
                for (double[] row : model.scores()) scores += row[c] * row[b];
                assertEquals(c == b ? 1 : 0, gram, EPS);
                assertEquals(c == b ? model.singular()[c] * model.singular()[c] : 0, scores, EPS);
            }
        }
    }

    @Test void truncatingTallMatrixRetainsTotalSumOfSquares() throws Exception {
        double[][] x = {{1,0},{0,3},{-1,0},{0,-3}};
        var fit = PcaReference.fit(x,1,"center");
        assertArrayEquals(new double[]{Math.sqrt(18)}, fit.singular(), EPS);
        assertEquals(20, fit.totalSS(), EPS);
        assertEquals(1, fit.loadings()[1][0], EPS);
        verify(x,fit,false);
    }

    @Test void wideMatrixUsesRightSingularVectorsAndDoesNotChangeInput() throws Exception {
        double[][] x = {{1,4,2,9},{7,2,3,3},{2,7,0,0}};
        var fit = PcaReference.fit(x,2,"center");
        assertArrayEquals(new double[]{1,4,2,9}, x[0]);
        assertArrayEquals(new double[]{7,2,3,3}, x[1]);
        assertArrayEquals(new double[]{2,7,0,0}, x[2]);
        assertArrayEquals(new double[]{10.0/3,13.0/3,5.0/3,4}, fit.center(), EPS);
        assertArrayEquals(new double[]{1,1,1,1}, fit.scale());
        verify(x,fit,true);
    }

    @Test void sampleStandardDeviationUsesDegreesOfFreedom() throws Exception {
        double[][] x = {{1,2},{3,1},{5,2},{7,1}};
        var fit = PcaReference.fit(x,2,"standard");
        assertArrayEquals(new double[]{4,1.5}, fit.center(), EPS);
        assertArrayEquals(new double[]{Math.sqrt(20.0/3), Math.sqrt(1.0/3)}, fit.scale(), EPS);
        assertEquals(6, fit.totalSS(), EPS);
        verify(x,fit,true);
    }

    @Test void uncenteredSquareAllowsAllComponents() throws Exception {
        double[][] x = {{4,1},{0,3}};
        var fit = PcaReference.fit(x,2,"none");
        assertArrayEquals(new double[]{0,0}, fit.center());
        assertArrayEquals(new double[]{1,1}, fit.scale());
        verify(x,fit,true);
        assertThrows(IOException.class, () -> PcaReference.fit(x,2,"center"));
    }

    @Test void binomialScalingChecksBoundsAndMeans() throws Exception {
        double[][] x = {{0,0},{0,1},{1,2},{1,1}};
        var fit = PcaReference.fit(x,2,"binomial");
        assertArrayEquals(new double[]{0.5,1}, fit.center(), EPS);
        assertArrayEquals(new double[]{Math.sqrt(0.375),Math.sqrt(0.5)}, fit.scale(), EPS);
        verify(x,fit,true);
        for (double value : new double[]{-0.01,2.01})
            assertThrows(IOException.class, () -> PcaReference.fit(new double[][]{{1},{value}},1,"binomial"));
        for (double value : new double[]{0,2})
            assertThrows(IOException.class, () -> PcaReference.fit(new double[][]{{value},{value}},1,"binomial"));
    }

    @Test void tinyValuesUseRelativeRankAndStableStandardization() throws Exception {
        var tiny = PcaReference.fit(new double[][]{{-1e-150},{1e-150}},1,"center");
        assertEquals(Math.sqrt(2), tiny.singular()[0]/1e-150, EPS);
        assertEquals(2.0, tiny.totalSS()/1e-300, EPS);
        for (double magnitude : new double[]{1e-250,1e250}) {
            var fit = PcaReference.fit(new double[][]{{-magnitude},{0},{magnitude}},1,"standard");
            assertEquals(1, fit.scale()[0]/magnitude, EPS);
            assertEquals(2, fit.totalSS(), EPS);
        }
    }

    @Test void repeatedAndCollinearFeaturesDoNotInventRank() throws Exception {
        double[][] x = {{1,2,0.1},{3,6,0.1},{5,10,0.1}};
        verify(x,PcaReference.fit(x,1,"center"),true);
        assertThrows(IOException.class, () -> PcaReference.fit(x,2,"center"));
        assertThrows(IOException.class, () -> PcaReference.fit(x,1,"standard"));
        assertThrows(IOException.class, () -> PcaReference.fit(new double[][]{{0},{0}},1,"none"));
        assertThrows(IOException.class, () -> PcaReference.fit(new double[][]{{0.1},{0.1},{0.1}},1,"center"));
    }

    @Test void rejectsMalformedAndNonfiniteInputs() {
        for (double[][] x : new double[][][]{null, {}, {{1}}, {null,{2}}, {{1},null}, {{},{}}, {{1},{1,2}}})
            assertThrows(IOException.class, () -> PcaReference.fit(x,1,"none"));
        for (double v : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY, 1e200, 1e-250})
            assertThrows(IOException.class, () -> PcaReference.fit(new double[][]{{0},{v}},1,"none"));
        double[][] x = {{0},{1}};
        assertThrows(IOException.class, () -> PcaReference.fit(x,1,null));
        assertThrows(IOException.class, () -> PcaReference.fit(x,1,"guess"));
        assertThrows(IOException.class, () -> PcaReference.fit(x,0,"none"));
        assertThrows(IOException.class, () -> PcaReference.fit(x,2,"none"));
    }
}
