/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Arrays;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class Deseq2FitTest {
    private static final double LN2 = Math.log(2);
    private static final double RIDGE = 1e-6 / (LN2 * LN2);

    private static double[] ones(int n) {
        double[] x = new double[n];
        Arrays.fill(x, 1);
        return x;
    }

    private static Deseq2Fit intercept(int n, double minMu) {
        double[][] x = new double[n][1];
        for (double[] row : x) row[0] = 1;
        return new Deseq2Fit(x, minMu);
    }

    private static Deseq2Fit groups() {
        return new Deseq2Fit(new double[][]{{1,0},{1,0},{1,0},{0,1},{0,1},{0,1}}, .5);
    }

    @Test void interceptUsesArithmeticNormalizedMeanAndIgnoresWorkingFloor() {
        int[] y = {0,3,2,8};
        double[] factors = {.5,1,2,2};
        var fit = intercept(4,8).fit(y,factors,.5);
        // Mean of 0,3,1,4 is 2. The four information weights are 2/3, 1, 4/3, 4/3.
        assertEquals(1,fit.iterations());
        assertArrayEquals(new double[]{1},fit.beta(),1e-14);
        assertArrayEquals(new double[]{1,2,4,4},fit.mu(),1e-14);
        assertArrayEquals(new double[]{2.0/13,3.0/13,4.0/13,4.0/13},fit.hat(),1e-14);
        assertEquals(Math.sqrt(3.0/13)/LN2,fit.se()[0],1e-14);
        // For size 2, P(Y=k) = (k+1) p^2 (1-p)^k, p = 2/(2+mu).
        double expected = Math.log(4.0/9) + Math.log(1.0/8)
                + Math.log(3.0/9 * Math.pow(2.0/3,2)) + 8 * Math.log(2.0/3);
        assertEquals(expected,fit.logLikelihood(),1e-12);
    }

    @Test void distinctGroupMeansHaveLog2CoefficientsAndNaturalScalePenalty() {
        int[] counts = {0,1,2,2,4,6};
        var fit = groups().fit(counts,ones(6),1);
        assertEquals(4,fit.iterations());
        assertEquals(0,fit.beta()[0],2e-9);
        assertEquals(2,fit.beta()[1],2e-6);
        // Size 1 gives the geometric distribution. The second group has
        // average 4 and the penalized score vanishes at the fitted mean.
        double b = fit.beta()[1]*LN2, mu = Math.exp(b);
        assertEquals(0,3*(4-mu)/(1+mu) - RIDGE*b,1e-11);
        assertArrayEquals(new double[]{1,1,1,mu,mu,mu},fit.mu(),2e-9);
        assertEquals(-6*Math.log(2) + 12*Math.log(mu) - 15*Math.log1p(mu),
                fit.logLikelihood(),1e-11);
    }

    @Test void nonorthogonalDesignUsesSandwichCovarianceAndRegularizedLeverages() {
        double[][] x = {{1,0},{1,0},{1,0},{1,1},{1,1},{1,1}};
        var fit = new Deseq2Fit(x,.5).fit(new int[]{1,1,1,4,4,4},ones(6),1);
        double a = fit.mu()[0] / (1+fit.mu()[0]);
        double b = fit.mu()[3] / (1+fit.mu()[3]);
        // Invert X'WX + dI analytically. B X'WX B = B - d B^2.
        double u = 3*(a+b) + RIDGE, v = 3*b, w = 3*b + RIDGE;
        double det = u*w - v*v;
        double b00 = w/det, b01 = -v/det, b11 = u/det;
        assertEquals(Math.sqrt(b00 - RIDGE*(b00*b00 + b01*b01))/LN2,fit.se()[0],1e-12);
        assertEquals(Math.sqrt(b11 - RIDGE*(b11*b11 + b01*b01))/LN2,fit.se()[1],1e-12);
        for (int i=0;i<3;i++) {
            assertEquals(a*b00,fit.hat()[i],1e-12);
            assertEquals(b*(b00 + 2*b01 + b11),fit.hat()[i+3],1e-12);
        }
    }

    @Test void zeroGroupUsesClampedWorkingWeightsButUnclampedReportedLikelihood() {
        var fit = groups().fit(new int[]{0,0,0,1,1,1},ones(6),1);
        // At the 0.5 floor each zero contributes w=1/3, z=log(0.5)-1.
        double b = (Math.log(.5)-1)/(1+RIDGE);
        assertEquals(3,fit.iterations());
        assertEquals(b/LN2,fit.beta()[0],1e-12);
        assertEquals(Math.exp(b),fit.mu()[0],1e-12);
        assertTrue(fit.mu()[0] < .5);
        assertEquals(1/(1+RIDGE)/LN2,fit.se()[0],1e-12);
        assertEquals(1.0/3/(1+RIDGE),fit.hat()[0],1e-12);
        assertEquals(-3*Math.log1p(Math.exp(b)) - 6*LN2,fit.logLikelihood(),1e-12);
    }

    @Test void nestedThreeGroupComparisonHasExactChiSquareTwoTail() {
        var full = new Deseq2Fit(new double[][]{{1,0,0},{1,0,0},{0,1,0},{0,1,0},{0,0,1},{0,0,1}},.5);
        var reduced = intercept(6,.5);
        int[] y = {0,2,0,6,2,8};
        var f = full.fit(y,ones(6),1);
        var r = reduced.fit(y,ones(6),1);
        var test = Deseq2Fit.likelihoodRatio(f,r,full.nestedDegreesFreedom(reduced));
        assertEquals(2,test.degreesFreedom());
        double ll = 0;
        for (int i=0;i<y.length;i++)
            ll += y[i]*Math.log(f.mu()[i]) - (y[i]+1)*Math.log1p(f.mu()[i]);
        double gain = ll - (18*Math.log(3) - 24*Math.log(4));
        assertTrue(gain > 0);
        assertEquals(2*gain,test.statistic(),1e-11);
        assertEquals(Math.exp(-gain),test.pvalue(),1e-12);
    }

    @Test void likelihoodRatioRetainsNegativeGainAndRejectsInconsistentFits() {
        var full = new Deseq2Fit.Estimate(new double[2],ones(2),ones(4),new double[4],-5.25,3);
        var reduced = new Deseq2Fit.Estimate(new double[1],ones(1),ones(4),new double[4],-5,1);
        var test = Deseq2Fit.likelihoodRatio(full,reduced,1);
        assertEquals(-.5,test.statistic());
        assertEquals(1,test.pvalue());
        assertThrows(IllegalArgumentException.class, () -> Deseq2Fit.likelihoodRatio(full,reduced,2));
        assertThrows(IllegalArgumentException.class, () -> Deseq2Fit.likelihoodRatio(reduced,reduced,0));
        var other = intercept(3,.5).fit(new int[]{1,2,3},ones(3),1);
        assertThrows(IllegalArgumentException.class, () -> Deseq2Fit.likelihoodRatio(full,other,1));
        var invalid = new Deseq2Fit.Estimate(new double[1],ones(1),ones(4),new double[4],Double.NaN,1);
        assertThrows(ArithmeticException.class, () -> Deseq2Fit.likelihoodRatio(full,invalid,1));
    }

    @Test void relativeRankAndNestingAllowRescaledAndRecombinedColumns() {
        var full = new Deseq2Fit(new double[][]{{1,0,0},{1,0,0},{0,1e-12,0},
                {0,1e-12,0},{0,0,1e12},{0,0,1e12}},.5);
        var reduced = new Deseq2Fit(new double[][]{{0,1e9},{0,1e9},{1e-9,1e9},
                {1e-9,1e9},{-1e-9,1e9},{-1e-9,1e9}},.5);
        assertEquals(1,full.nestedDegreesFreedom(reduced));
        assertEquals(2,full.nestedDegreesFreedom(intercept(6,.5)));
        var outside = new Deseq2Fit(new double[][]{{1e-12},{0},{0},{0},{0},{0}},.5);
        assertThrows(IllegalArgumentException.class, () -> full.nestedDegreesFreedom(outside));
        assertThrows(IllegalArgumentException.class, () -> full.nestedDegreesFreedom(intercept(5,.5)));
        assertThrows(IllegalArgumentException.class, () -> full.nestedDegreesFreedom(intercept(6,.1)));
        assertThrows(IllegalArgumentException.class, () -> full.nestedDegreesFreedom(full));
    }

    @Test void rejectsRankDeficiencyAndMalformedDesignsBeforeFitting() {
        for (double[][] x : new double[][][]{
                {}, {{1,0},{1,1}}, {{1},{1,2}}, {{1},{Double.NaN}},
                {{1,0},{1,0},{1,0}}, {{1,2},{2,4},{3,6}},
                {{1,1},{1,1+1e-9},{1,1-1e-9}}})
            assertThrows(IllegalArgumentException.class, () -> new Deseq2Fit(x,.5));
        for (double min : new double[]{0,-1,Double.NaN,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> intercept(3,min));
    }

    @Test void invalidCountsOffsetsAndDispersionsCannotProduceEstimates() {
        var model = intercept(3,.5);
        int[] counts = {1,2,3};
        assertThrows(IllegalArgumentException.class, () -> model.fit(new int[3],ones(3),1));
        assertThrows(IllegalArgumentException.class, () -> model.fit(new int[]{1,-1,3},ones(3),1));
        assertThrows(IllegalArgumentException.class, () -> model.fit(new int[]{1,2},ones(3),1));
        assertThrows(IllegalArgumentException.class, () -> model.fit(counts,ones(2),1));
        for (double bad : new double[]{0,-1,Double.NaN,Double.POSITIVE_INFINITY,Double.MIN_VALUE}) {
            assertThrows(IllegalArgumentException.class, () -> model.fit(counts,ones(3),bad));
            assertThrows(IllegalArgumentException.class, () -> model.fit(counts,new double[]{1,bad,1},1));
        }
    }

    @Test void unstableCoefficientsRequestOptimizerWithoutAffectingOtherRows() {
        double[][] x = {{.001},{.001},{.001}};
        var model = new Deseq2Fit(x,.5);
        int[] y = {10,10,10};
        double[] factors = ones(3);
        x[0][0] = 1;
        var error = assertThrows(ArithmeticException.class, () -> model.fit(y,factors,1));
        assertTrue(error.getMessage().contains("optimizer"));
        assertArrayEquals(new int[]{10,10,10},y);
        assertArrayEquals(ones(3),factors);
        var next = model.fit(new int[]{1,1,1},factors,1);
        assertEquals(0,next.beta()[0],1e-6);
        assertArrayEquals(ones(3),next.mu(),1e-9);
    }
}
