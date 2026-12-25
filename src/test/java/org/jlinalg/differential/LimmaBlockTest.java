/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.differential;

import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class LimmaBlockTest {
    private static final double EPS = 1e-10;

    private static double[][] intercept(int n) {
        double[][] x = new double[n][1];
        for (var row : x) row[0] = 1;
        return x;
    }

    @Test void pairedPrecisionWeightsHaveAnIndependentClosedForm() {
        String[] id = {"A","B","A","B"};
        double[][] y = {{1,2,3,5},{1,2,3,5}};
        double[][] w = {{1,4,9,16},{4,16,36,64}};
        double[][] x = intercept(4);
        var result = LimmaLinearFit.fit(y, x, w, null, new LimmaBlock(id, .5));
        // For each pair P = 4/3 * [[w1,-sqrt(w1*w2)/2],[-sqrt(w1*w2)/2,w2]].
        // The three cross-products 1'P1, 1'Py, y'Py are 4/3 times 19, 82 and 409.
        double variance = (4.0 / 9) * (409 - 82.0 * 82 / 19);
        assertEquals(3, result.residualDf());
        for (int i = 0; i < 2; i++) {
            assertEquals(82.0 / 19, result.coefficients()[i][0], EPS);
            assertEquals(Math.sqrt(3.0 / 76) / (i+1), result.unscaled()[i][0], EPS);
            assertEquals(variance * (i == 0 ? 1 : 4), result.variances()[i], EPS);
            assertEquals(2.75, result.averages()[i], EPS);
        }
        assertArrayEquals(new String[]{"A","B","A","B"}, id);
        assertArrayEquals(new double[]{1,2,3,5}, y[0]);
        assertArrayEquals(new double[]{1,4,9,16}, w[0]);
        assertTrue(Arrays.deepEquals(intercept(4), x));
    }

    @Test void negativeCorrelationInflatesPairedDifferenceError() {
        String[] id = {"A","B","C","A","B","C"};
        double[][] x = {{1,0},{1,0},{1,0},{1,1},{1,1},{1,1}};
        double[][] contrast = {{0},{1}};
        var r = LimmaLinearFit.fit(new double[][]{{1,2,6,2,8,8}}, x, null, contrast, new LimmaBlock(id, -.5));
        assertEquals(3, r.coefficients()[0][0], EPS);
        assertEquals(Math.sqrt(2 * (1 + .5) / 3), r.unscaled()[0][0], EPS);
        // Paired residual sums of squares are 14 and 24, with cross-product 12.
        assertEquals((14 + 24 + 12) / (.75 * 4), r.variances()[0], EPS);
        assertEquals(4, r.residualDf());
        assertArrayEquals(new double[]{0}, contrast[0]);
        assertArrayEquals(new double[]{1}, contrast[1]);
    }

    private static void same(LimmaLinearFit.Result expected, LimmaLinearFit.Result actual) {
        assertEquals(expected.residualDf(), actual.residualDf());
        assertArrayEquals(expected.averages(), actual.averages(), EPS);
        assertArrayEquals(expected.variances(), actual.variances(), EPS);
        for (int i = 0; i < expected.coefficients().length; i++) {
            assertArrayEquals(expected.coefficients()[i], actual.coefficients()[i], EPS);
            assertArrayEquals(expected.unscaled()[i], actual.unscaled()[i], EPS);
        }
        for (int i = 0; i < expected.correlation().length; i++)
            assertArrayEquals(expected.correlation()[i], actual.correlation()[i], EPS);
    }

    @Test void zeroCorrelationRecoversTheIndependentFitAndItsContrasts() {
        double[][] x = {{1,0},{1,1},{1,2},{1,0},{1,2},{1,4}};
        double[][] y = {{3,8,2,4,0,4},{7,2,5,1,2,3}};
        double[][] w = {{1,4,2,9,1,2},{2,2,1,3,4,5}};
        double[][] c = {{1,1},{1,-1}};
        var block = new LimmaBlock(new String[]{"D","B","C","B","C","D"}, 0);
        same(LimmaLinearFit.fit(y,x,null,null), LimmaLinearFit.fit(y,x,null,null,block));
        same(LimmaLinearFit.fit(y,x,w,c), LimmaLinearFit.fit(y,x,w,c,block));
    }

    @Test void samplePermutationAndBlockRenamingPreserveMixedSizeFit() {
        var first = LimmaLinearFit.fit(new double[][]{{8,1,3,4,2,6}},
                new double[][]{{1,0},{1,1},{1,0},{1,1},{1,2},{1,0}},
                new double[][]{{4,1,2,1,5,2}}, null,
                new LimmaBlock(new String[]{"a","b","a","c","a","b"}, .3));
        // Sample order 4, 2, 6, 5, 3, 1 puts the singleton first.
        var next = LimmaLinearFit.fit(new double[][]{{4,1,6,2,3,8}},
                new double[][]{{1,1},{1,1},{1,0},{1,2},{1,0},{1,0}},
                new double[][]{{1,1,2,5,2,4}}, null,
                new LimmaBlock(new String[]{"X","Y","Y","Z","Z","Z"}, .3));
        same(first,next);
    }

    @Test void rejectsSingularCovarianceAndIncompletePrecisionData() {
        String[] groups = {"a","b","a","a"};
        for (double rho : new double[]{-1,-.5001,-.5,1,1.2,Double.NaN,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> new LimmaBlock(groups,rho));
        assertThrows(IllegalArgumentException.class, () -> new LimmaBlock(new String[]{"a","a","b","b"},-1));
        var valid = new LimmaBlock(groups,-.49);
        double[][] y = {{1,2,3,5}};
        assertThrows(IllegalArgumentException.class, () -> LimmaLinearFit.fit(y, intercept(4), null, null,
                new LimmaBlock(new String[]{"a","a","b"},.3)));
        for (double weight : new double[]{-1,0,1e-16,Double.NaN,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> LimmaLinearFit.fit(y, intercept(4),
                    new double[][]{{1,1,weight,1}}, null, valid));
    }

    @Test void subjectMeansAloneCannotSeparateTheTwoVarianceComponents() {
        String[] id = {"a","b","c","d","a","b","c","d"};
        double[][] x = new double[8][4];
        for (int i = 0; i < 4; i++) {
            x[i][i] = 1;
            x[i + 4][i] = -1;
        }
        double[][] y = {{1,3,6,8,3,5,8,10}, {1,2,3,4,5,6,7,8}};
        assertThrows(IllegalArgumentException.class,
                () -> LimmaDuplicateCorrelation.estimate(y, x, null, id, .15));
    }

    private static double fisher(double r) {
        return .5 * Math.log((1 + r) / (1 - r));
    }

    @Test void duplicateCorrelationMatchesBalancedPairRemlAndTrimmedFisherMean() {
        String[] id = {"a","b","c","d","a","b","c","d"};
        double[][] y = {{1,3,6,8,3,5,8,10},{1,3,6,8,4,6,7,12},{1,4,5,9,4,6,5,11},
                        {1,3,2,5,4,0,6,3},{1,3,5,7,6,2,4,9}};
        var r = LimmaDuplicateCorrelation.estimate(y, intercept(8), null, id, .2);
        double[] values = r.correlations().clone();
        assertEquals(5, values.length);
        // Pair means 2,4,7,9, between SS=58 (3 df), within SS=8 (4 df).
        // REML intraclass correlation = (MSbetween-MSwithin)/(MSbetween+MSwithin).
        assertEquals(52.0 / 64, values[0], 1e-4);
        Arrays.sort(values);
        assertEquals(Math.tanh((fisher(values[1])+fisher(values[2])+fisher(values[3]))/3),r.consensus(),EPS);
        assertEquals(values[2],LimmaDuplicateCorrelation.estimate(y,intercept(8),null,id,.5).consensus(),EPS);
        assertArrayEquals(new double[]{1,3,6,8,3,5,8,10},y[0]);
        assertArrayEquals(new String[]{"a","b","c","d","a","b","c","d"},id);
        for (double trim : new double[]{-.01,.5001,Double.NaN})
            assertThrows(IllegalArgumentException.class, () -> LimmaDuplicateCorrelation.estimate(y,intercept(8),null,id,trim));
    }

    @Test void singletonOrDesignEncodedSubjectsUseIndependentErrors() {
        double[][] y = {{1,2,4,3,2,5,3,7},{3,9,1,2,6,2,8,5}};
        assertEquals(0, LimmaDuplicateCorrelation.estimate(y, intercept(8), null,
                new String[]{"a","b","c","d","e","f","g","h"},.15).consensus());
        double[][] x = {{1,0},{1,0},{1,0},{1,0},{0,1},{0,1},{0,1},{0,1}};
        assertEquals(0, LimmaDuplicateCorrelation.estimate(y,x,null,
                new String[]{"x","x","x","x","y","y","y","y"},.15).consensus());
    }

    @Test void excludeUndefinedOnlyFromTheCorrelationAndRequireReplication() {
        String[] labels = {"a","b","c","d","a","b","c","d"};
        double[][] y = {new double[8], {1,3,6,8,3,5,8,10}};
        var fit = LimmaDuplicateCorrelation.estimate(y, intercept(8), null, labels, .15);
        assertEquals(1, fit.excluded());
        assertTrue(Double.isNaN(fit.correlations()[0]));
        assertEquals("UNDEFINED", fit.status()[0]);
        assertEquals(fit.correlations()[1], fit.consensus(), EPS);
        assertThrows(IllegalArgumentException.class, () -> LimmaDuplicateCorrelation.estimate(
                new double[2][8], intercept(8), null, labels, .15));
        assertThrows(IllegalArgumentException.class, () -> LimmaDuplicateCorrelation.estimate(
                y, intercept(8), null, new String[]{"a","b","c","d","e","f","g","a"}, .15));
        assertThrows(IllegalArgumentException.class, () -> LimmaDuplicateCorrelation.estimate(
                y, intercept(8), null, new String[]{"a","a","a","a","a","a","a","a"}, .15));
    }
}
