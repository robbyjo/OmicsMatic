/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.util.Arrays;
import java.util.SplittableRandom;
import org.junit.jupiter.api.Test;

final class ScoreBootstrapTest {
    @Test void pairedResamplingMatchesExhaustiveLinesAndEveryCovarianceEntry() throws IOException {
        int n = 43, m = 23, count = 9;
        long seed = 98765;
        double[] x = new double[n], y = new double[n];
        for (int i = 0; i < n; i++) {
            x[i] = Math.sin(1.73*i) + .6*Math.cos(.37*i) + .03*(i-21);
            y[i] = 1.2*x[i] + .7*Math.sin(2.31*i + 1.8) + .25*Math.cos(.93*i);
        }
        double[] xx = x.clone(), yy = y.clone();
        var result = ScoreBootstrap.fit(x,y,count,m,seed);
        assertArrayEquals(xx,x);
        assertArrayEquals(yy,y);
        double[] point = reference(x,y);
        assertArrayEquals(point,result.slopes(),1e-9);
        assertArrayEquals(relative(point),result.ratios(),1e-9);
        var rng = new SplittableRandom(seed);
        int[][] draws = new int[count][m];
        double[][] raw = new double[count][], ratios = new double[count][];
        for (int i = 0; i < count; i++) {
            double[] a = new double[m], b = new double[m];
            for (int j = 0; j < m; j++) {
                int index = draws[i][j] = rng.nextInt(n);
                a[j] = x[index];
                b[j] = y[index];
            }
            raw[i] = reference(a,b);
            ratios[i] = relative(raw[i]);
        }
        double fraction = (double)m/n;
        checkCovariance(raw,fraction,result.covariance());
        checkCovariance(ratios,fraction,result.ratioCovariance());
        shrink(ratios,0,fraction);
        for (int i = 0; i < count; i++)
            assertArrayEquals(ratios[i],result.ratioDraws()[i],1e-9);

        var exact = ScoreBootstrap.fit(x,y,count,m,123,true,draws);
        shrink(raw,1,fraction);
        checkCovariance(raw,1,exact.covariance());
        for (int i = 0; i < count; i++) {
            ratios[i] = relative(raw[i]);
            assertArrayEquals(ratios[i],exact.ratioDraws()[i],1e-9);
        }
        checkCovariance(ratios,1,exact.ratioCovariance());
        assertArrayEquals(result.slopes(),exact.slopes());
    }

    @Test void signFlipsStayInTheSampleAndOnlyArchiveLeavesOlsVarianceUnscaled() throws IOException {
        double[] x = {-2,-1,0,1,2,-2,-1,0,1,2};
        double[] y = {-4,-2,0,2,4,2,1,0,-1,-2};
        int[][] draws = {{0,1,2,3,4},{5,6,7,8,9}};
        var paper = ScoreBootstrap.fit(x,y,2,5,0,false,draws);
        var archive = ScoreBootstrap.fit(x,y,2,5,0,true,draws);
        assertEquals(1,paper.signFlips());
        assertEquals(1,archive.signFlips());
        assertEquals(.5,paper.slopes()[0],1e-14);
        assertEquals(2.25,paper.covariance()[0][0],1e-14);
        assertEquals(4.5,archive.covariance()[0][0],1e-14);
        for (int i = 1; i < 20; i++) {
            assertEquals(2.25,paper.covariance()[0][i],1e-14);
            assertEquals(4.5*Math.sqrt(.5),archive.covariance()[0][i],1e-14);
            assertEquals(0,paper.ratioCovariance()[i-1][i-1],1e-14);
            assertEquals((.5 + 1.5*Math.sqrt(.5))/2,archive.ratioDraws()[0][i-1],1e-14);
            assertEquals(1.5*Math.sqrt(.5)-.5,archive.ratioDraws()[1][i-1],1e-14);
        }
    }

    @Test void fullSizedDrawsMatchBetweenMethodsAndAllowNegativeSlopes() throws IOException {
        double[] x = {-2,-1,0,1,2}, y = {4,1,-1,-3,-4};
        int[][] draws = {{0,1,1,2,4},{0,2,3,3,4},{0,1,2,3,4}};
        var a = ScoreBootstrap.fit(x,y,3,5,9,false,draws);
        var b = ScoreBootstrap.fit(x,y,3,5,3,true,draws);
        assertTrue(a.slopes()[0] < 0);
        assertEquals(0,a.signFlips());
        for (int i = 0; i < 20; i++) assertArrayEquals(a.covariance()[i],b.covariance()[i]);
        for (int i = 0; i < 19; i++) assertArrayEquals(a.ratioCovariance()[i],b.ratioCovariance()[i]);
        for (int i = 0; i < 3; i++) assertArrayEquals(a.ratioDraws()[i],b.ratioDraws()[i]);
    }

    @Test void invalidOrSingularDrawsAreNeverOmittedOrResampled() {
        double[] x = {-2,-1,0,1,2}, y = {4,1,0,1,5};
        int[][] draws = {{0,1,2},{1,1,1},{2,3,4}};
        var error = assertThrows(IOException.class,() -> ScoreBootstrap.fit(x,y,3,3,0,false,draws));
        assertTrue(error.getMessage().contains("replicate 2"));
        assertThrows(IOException.class,() -> ScoreBootstrap.fit(x,y,2,3,0,false,draws));
        assertThrows(IOException.class,() -> ScoreBootstrap.fit(x,y,3,4,0,false,draws));
        draws[1][0] = x.length;
        assertThrows(IOException.class,() -> ScoreBootstrap.fit(x,y,3,3,0,true,draws));
        draws[1][0] = -1;
        assertThrows(IOException.class,() -> ScoreBootstrap.fit(x,y,3,3,0,true,draws));
        assertThrows(IOException.class,() -> ScoreBootstrap.fit(x,y,1,4,0));
        assertThrows(IOException.class,() -> ScoreBootstrap.fit(x,y,3,6,0));
        assertThrows(IOException.class,() -> ScoreBootstrap.fit(x,y,3,1,0));
        for (double v : new double[]{4,4+1e-12,Double.NaN,Double.POSITIVE_INFINITY}) {
            y[4] = v;
            assertThrows(IOException.class,() -> ScoreBootstrap.fit(x,y,3,3,0));
        }
    }

    private static double[] relative(double[] slopes) {
        return Arrays.stream(slopes,1,20).map(v -> v/slopes[0]).toArray();
    }

    private static double mean(double[][] data, int j) {
        return Arrays.stream(data).mapToDouble(row -> row[j]).average().orElseThrow();
    }

    private static void shrink(double[][] data, int from, double fraction) {
        for (int j = from; j < data[0].length; j++) {
            double avg = mean(data,j);
            for (double[] row : data) row[j] = avg + Math.sqrt(fraction)*(row[j]-avg);
        }
    }

    private static void checkCovariance(double[][] data, double scale, double[][] observed) {
        int n = data[0].length;
        assertEquals(n,observed.length);
        for (int i = 0; i < n; i++) for (int j = 0; j < n; j++) {
            double a = mean(data,i), b = mean(data,j), sum = 0;
            for (double[] row : data) sum += (row[i]-a)*(row[j]-b);
            assertEquals(scale*sum/(data.length-1),observed[i][j],1e-9,"entry " + i + "," + j);
        }
    }

    // Independent least squares and exhaustive two-point vertices of the pinball loss.
    private static double[] reference(double[] x, double[] y) {
        double mx = Arrays.stream(x).average().orElseThrow(), my = Arrays.stream(y).average().orElseThrow();
        double xx = 0, xy = 0;
        double[] slope = new double[20], best = new double[20];
        Arrays.fill(best,Double.POSITIVE_INFINITY);
        for (int i = 0; i < x.length; i++) {
            xx += (x[i]-mx)*(x[i]-mx);
            xy += (x[i]-mx)*(y[i]-my);
            for (int j = 0; j < i; j++) {
                if (x[i] == x[j]) continue;
                double b = (y[i]-y[j])/(x[i]-x[j]);
                double positive = 0, negative = 0;
                for (int l = 0; l < x.length; l++) {
                    double r = (y[l]-y[i]) - b*(x[l]-x[i]);
                    positive += Math.max(r,0);
                    negative -= Math.min(r,0);
                }
                for (int k = 1; k < 20; k++) {
                    double cost = k*positive + (20-k)*negative;
                    if (cost < best[k]) {
                        slope[k] = b;
                        best[k] = cost;
                    }
                }
            }
        }
        slope[0] = xy/xx;
        return slope;
    }
}
