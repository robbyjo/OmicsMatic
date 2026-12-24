/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Arrays;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class Deseq2CooksTest {
    private static double[] repeat(int n, double value) {
        double[] x = new double[n];
        Arrays.fill(x, value);
        return x;
    }

    private static Deseq2Cooks intercept(int n) {
        double[][] design = new double[n][1];
        for (double[] row : design) row[0] = 1;
        return new Deseq2Cooks(design);
    }

    @Test void onlyReplicatedCellsContributeToMaximumButAllSamplesContributeToMean() {
        double[][] design = {{1,-0.0},{1,1},{1,0},{1,1},{1,0}};
        var diagnostics = new Deseq2Cooks(design);
        assertEquals(3, diagnostics.eligibleSamples());
        // Closed form for the 99th percentile of F(2,3).
        assertEquals(1.5 * (Math.pow(100, 2.0/3) - 1), diagnostics.cutoff(), 1e-10);
        design[0][1] = 1;
        var r = diagnostics.evaluate(new int[]{0,200,40,0,40}, new double[]{1,100,2,1,1},
                new double[]{4,1,40,2,20}, new double[]{.25,.5,.3,.2,.25});
        // Normalized values 0,2,20,0,40. Eligible median 20, median squared error 400.
        assertEquals((2.04 * 400 - 12.4) / (12.4 * 12.4), r.dispersion(), 1e-14);
        assertArrayEquals(new double[]{.04057870040483694,6360.250856522103,0,
                .02728625295293476,.04211684246394485}, r.distances(), 1e-10);
        assertEquals(r.distances()[4], r.maximum());
        assertTrue(r.distances()[1] > r.maximum());
    }

    @Test void trimsTwiceAndTakesLargerVarianceAcrossCells() {
        double[][] design = {{1,0},{1,0},{1,0},{1,0},{1,1},{1,1},{1,1},{1,1}};
        var diagnostics = new Deseq2Cooks(design);
        int[] counts = {0,10,30,60,8,8,8,8};
        var r = diagnostics.evaluate(counts, repeat(8,1), repeat(8,10), repeat(8,.25));
        // Group one has center 20 and squared errors 400,100,100,1600. Group two is constant.
        assertEquals((1.86 * 250 - 16.5) / (16.5 * 16.5), r.dispersion(), 1e-14);
        assertEquals(8, diagnostics.eligibleSamples());
        assertArrayEquals(new int[]{0,10,30,60,8,8,8,8}, counts);
        assertEquals(r.distances()[3], r.maximum());
    }

    @Test void trimAndScaleChangeAtTwentyFourReplicates() {
        for (int n : new int[]{23,24}) {
            int[] counts = new int[n];
            Arrays.setAll(counts, i -> i * 10);
            double mean = (n-1)*5;
            // After trimming the squared deviations, 13 or 18 terms remain.
            double variance = n == 23 ? 1.86 * 47900 / 13 : 1.51 * 77250 / 18;
            var r = intercept(n).evaluate(counts, repeat(n,1), repeat(n,mean), repeat(n,1.0/n));
            assertEquals((variance-mean) / (mean*mean), r.dispersion(), 1e-14);
        }
    }

    @Test void continuousDesignWithoutReplicatesUsesPooledVarianceAndNoMaximum() {
        var diagnostics = new Deseq2Cooks(new double[][]{{1,.1},{1,.2},{1,.3},{1,.4},{1,.5}});
        assertEquals(0, diagnostics.eligibleSamples());
        var r = diagnostics.evaluate(new int[]{0,0,0,0,100}, repeat(5,1), repeat(5,20), repeat(5,.4));
        assertEquals((1.51 * 1600 - 20) / 400, r.dispersion(), 1e-14);
        assertTrue(Double.isFinite(r.distances()[4]));
        assertTrue(Double.isNaN(r.maximum()));
        assertTrue(Double.isFinite(diagnostics.cutoff()));
        assertTrue(Double.isNaN(new Deseq2Cooks(new double[][]{{1,0},{1,1}}).cutoff()));
    }

    @Test void leverageAtOneAndUnavailableValuesFollowIeeeArithmetic() {
        var diagnostics = intercept(3);
        int[] counts = {2,2,2};
        double[] factors = repeat(3,1);
        var r = diagnostics.evaluate(counts, factors, new double[]{1,2,2}, new double[]{1,.2,.2});
        assertEquals(.04, r.dispersion());
        assertEquals(Double.POSITIVE_INFINITY, r.maximum());
        for (double h : new double[]{1,Double.NaN,Double.POSITIVE_INFINITY}) {
            var missing = diagnostics.evaluate(counts, factors, repeat(3,2), new double[]{h,.2,.2});
            assertTrue(Double.isNaN(missing.distances()[0]));
            assertTrue(Double.isNaN(missing.maximum()));
        }
        var zeros = diagnostics.evaluate(new int[3], factors, new double[3], repeat(3,.2));
        assertTrue(Double.isNaN(zeros.dispersion()));
        assertTrue(Double.isNaN(zeros.maximum()));
    }

    @Test void ambiguousTextKeysCannotSilentlyMergeReplicateGroups() {
        // Both 1_1_23 and 1_12_3 become 1123 in robustMethodOfMomentsDisp.
        double[][] collision = {{1,1,23},{1,1,23},{1,1,23},{1,12,3},{1,7,6}};
        var error = assertThrows(IllegalArgumentException.class, () -> new Deseq2Cooks(collision));
        assertTrue(error.getMessage().contains("Ambiguous"));
        assertThrows(IllegalArgumentException.class, () -> new Deseq2Cooks(
                new double[][]{{1,1},{1,1},{1,Math.nextUp(1.0)},{1,2}}));
        // No triplicate cell means R uses the pooled variance and never creates compact keys.
        assertEquals(0, new Deseq2Cooks(new double[][]{{1,1,23},{1,1,23},{1,12,3},{1,7,6}}).eligibleSamples());
    }

    @Test void rejectsMalformedMatrixAndInvalidFeatureInputs() {
        assertThrows(IllegalArgumentException.class, () -> new Deseq2Cooks(new double[][]{{1},{1,2}}));
        assertThrows(IllegalArgumentException.class, () -> new Deseq2Cooks(new double[][]{{1},{Double.NaN}}));
        var diagnostics = intercept(3);
        double[] ones = repeat(3,1);
        assertThrows(IllegalArgumentException.class, () -> diagnostics.evaluate(new int[2],ones,ones,ones));
        assertThrows(IllegalArgumentException.class, () -> diagnostics.evaluate(new int[]{0,-1,0},ones,ones,ones));
        assertThrows(IllegalArgumentException.class, () -> diagnostics.evaluate(new int[3],new double[3],ones,ones));
        assertThrows(IllegalArgumentException.class, () -> diagnostics.evaluate(new int[3],ones,repeat(3,-1),ones));
    }
}
