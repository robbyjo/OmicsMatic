/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import java.util.Arrays;
import org.junit.jupiter.api.Test;

import static org.junit.jupiter.api.Assertions.*;

class Deseq2RlogTest {
    private static final double NA = Double.NaN;
    private static final double EXCLUDED = Double.NEGATIVE_INFINITY;
    private static final double TOL = 1e-10;

    private static int[][] counts() {
        return new int[][]{
                {0,0,0,0}, {10,39,56,81}, {1,0,0,0}, {11,4,89,2},
                {4,4,4,4}, {600,20,20,4}, {0,0,1,3}};
    }

    private static double[] factors() { return new double[]{.5,1,1.75,2}; }
    private static double[] dispersions() { return new double[]{NA,.12,.25,.35,.14,.07,1.25}; }

    // R 4.6.1, DESeq2 1.52.0. Start with DESeqDataSetFromMatrix and design ~1,
    // set sizeFactors, call DESeq2:::getBaseMeansAndVariances, assign mcols(dds)$dispFit,
    // then call rlog(dds, blind=FALSE) with the optional arguments in each test.
    // Iterations come from fitNbinomGLMs on the same non-excluded rows with
    // rlogData's model, lambda and betaTol=1e-4, useOptim=FALSE, useQR=TRUE.
    @Test void weightedPriorAndRegularizedValuesMatchDESeq2() {
        var fit = Deseq2Rlog.transform(counts(),factors(),dispersions(),null,null);
        assertEquals(12.569902692631022,fit.betaPriorVar(),TOL);
        assertArrayEquals(new double[]{EXCLUDED,4.9889864344265256,-1.9507605527843084,
                3.0931413232483762,1.7980665774379152,4.805688354590859,-.9345811831457357},
                fit.intercept(),TOL);
        assertArrayEquals(new int[]{0,3,3,7,3,9,5},fit.iterations());
        double[][] expected = {
                {0,0,0,0},
                {4.345481565680908,5.278432384363073,4.999754214469404,5.332340284266734},
                {.441206020328341,-2.309166324267621,-2.897376077187699,-3.037730350880578},
                {4.368053443355683,2.099342804230522,5.529148118455351,.3760598074373975},
                {2.926386808869292,1.987733907869902,1.229431882630021,1.048736311904359},
                {10.166502968668475,4.33135822202061,3.539764381387327,1.185188253322014},
                {-1.264922835555586,-1.915055964923581,-.8418580559052764,.2835003762069673}};
        assertEquals(expected.length,fit.values().length);
        for (int i = 0; i < expected.length; i++)
            assertArrayEquals(expected[i],fit.values()[i],TOL,"row " + i);
        assertTrue(fit.sparse());
    }

    @Test void weightedQuantileInterpolatesAcrossTiedLogFoldChanges() {
        int[][] y = {{4,4,4,4},{2,3,4,6},{5,3,5,3},{2,0,8,1}};
        var fit = Deseq2Rlog.transform(y,new double[]{1,1,1,1},new double[]{.2,.2,.2,.2},null,null);
        assertEquals(.76599003716689373,fit.betaPriorVar(),TOL);
        assertArrayEquals(new int[]{2,4,3,6},fit.iterations());
        assertArrayEquals(new double[]{1.1151180282445343,.5691870558123841,
                2.162901828709728,.8594269676777624},fit.values()[3],TOL);
        assertFalse(fit.sparse());
    }

    @Test void suppliedVarianceKeepsLowCountsAndSlowFitOnReferenceScale() {
        var fit = Deseq2Rlog.transform(counts(),factors(),dispersions(),null,.25);
        assertEquals(.25,fit.betaPriorVar());
        assertArrayEquals(new int[]{0,4,4,10,4,95,5},fit.iterations());
        assertArrayEquals(new double[]{-1.7525989458939044,-1.949503816610265,
                -1.990419172135449,-2.000180385865213},fit.values()[2],TOL);
        assertArrayEquals(new double[]{8.969245882076626,5.032786696599334,
                4.670182770810929,4.140934302231062},fit.values()[5],TOL);
    }

    @Test void frozenInterceptUsesTrainingZeroMaskAndRetainsFinalIteration() {
        double[] intercept = {2.5,3,EXCLUDED,1.25,-.5,8,1};
        double[] alpha = {.6,.12,NA,.35,.14,.07,1.25};
        var fit = Deseq2Rlog.transform(counts(),factors(),alpha,intercept,.55);
        // Row zero is zero only in the new data. Row two was zero during training.
        assertArrayEquals(new double[]{2.138391898762031,2.047202332326609,
                1.987586803555311,1.97560304609415},fit.values()[0],TOL);
        assertArrayEquals(new double[4],fit.values()[2]);
        assertArrayEquals(new int[]{6,8,0,100,5,10,4},fit.iterations());
        assertArrayEquals(new double[]{2.664776933285008,1.482413802059114,
                3.813277107235475,.9484389088522143},fit.values()[3],TOL);
        assertEquals(EXCLUDED,intercept[2]);
        assertFalse(fit.sparse());
    }

    @Test void sparseWarningUsesThreeStrictThresholdsOnNormalizedCounts() {
        int[][] y = new int[11][2];
        for (int[] row : y) { row[0] = 100; row[1] = 50; }
        y[0] = new int[]{200,0};   // total exactly 100, excluded from denominator
        y[1] = new int[]{360,10};  // exactly 90% from first sample
        y[2] = new int[]{202,0};   // one dominant sample among ten eligible genes
        double[] sf = {2,.5}, alpha = new double[y.length];
        Arrays.fill(alpha,.2);
        assertFalse(Deseq2Rlog.transform(y,sf,alpha,null,.5).sparse());
        y[3] = new int[]{200,0};
        assertTrue(Deseq2Rlog.transform(y,sf,alpha,null,.5).sparse());
    }

    @Test void inputsRemainUnchanged() {
        int[][] data = counts();
        double[] sf = factors(), alpha = dispersions();
        Deseq2Rlog.transform(data,sf,alpha,null,null);
        assertTrue(Arrays.deepEquals(counts(),data));
        assertArrayEquals(factors(),sf);
        assertArrayEquals(dispersions(),alpha);
    }

    @Test void rejectAmbiguousDimensionsAndInvalidParameters() {
        int[][] bad = counts();
        bad[1] = new int[]{1,2,3};
        assertThrows(IllegalArgumentException.class,
                () -> Deseq2Rlog.transform(bad,factors(),dispersions(),null,.25));
        bad[1] = new int[]{1,-1,3,5};
        assertThrows(IllegalArgumentException.class,
                () -> Deseq2Rlog.transform(bad,factors(),dispersions(),null,.25));
        assertThrows(IllegalArgumentException.class,
                () -> Deseq2Rlog.transform(counts(),new double[]{1,1},dispersions(),null,.25));
        assertThrows(IllegalArgumentException.class,
                () -> Deseq2Rlog.transform(counts(),factors(),new double[]{.25},null,.25));
        assertThrows(IllegalArgumentException.class,
                () -> Deseq2Rlog.transform(counts(),factors(),dispersions(),new double[]{1},.25));
        for (double invalid : new double[]{0,-1,NA,Double.POSITIVE_INFINITY}) {
            double[] sf = factors(), alpha = dispersions();
            sf[0] = invalid;
            alpha[1] = invalid;
            assertThrows(IllegalArgumentException.class,
                    () -> Deseq2Rlog.transform(counts(),sf,dispersions(),null,.25));
            assertThrows(IllegalArgumentException.class,
                    () -> Deseq2Rlog.transform(counts(),factors(),alpha,null,.25));
            assertThrows(IllegalArgumentException.class,
                    () -> Deseq2Rlog.transform(counts(),factors(),dispersions(),null,invalid));
        }
    }
}
