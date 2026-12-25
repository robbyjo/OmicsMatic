/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.stats.Alternative.*;
import static org.jlinalg.stats.RCorrelation.Inference.*;
import static org.jlinalg.stats.RCorrelation.*;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

class RCorrelationTest {
    private static double[] seq(int n) { return IntStream.range(0,n).asDoubleStream().toArray(); }

    @Test void bothExtremePermutationsAreIncluded() {
        var x = seq(9);
        assertEquals(2.0/362880, spearman(x,x,TWO_SIDED,true).p());
        assertEquals(1.0/362880, spearman(x,x,GREATER,true).p());
        assertEquals(1, spearman(x,x,LESS,true).p());
        var y = new double[]{8,7,6,5,4,3,2,1,0};
        assertEquals(1.0/362880, spearman(x,y,LESS,true).p());
        assertEquals(1, spearman(x,y,GREATER,true).p());
        assertEquals(240, spearman(x,y,TWO_SIDED,true).statistic());
    }

    @Test void permutationMassAtObservedStatisticBelongsToBothTails() {
        var x = seq(3);
        var y = new double[]{1,3,2};
        assertEquals(0.5,spearman(x,y,GREATER,true).p());
        assertEquals(5.0/6,spearman(x,y,LESS,true).p());
        assertEquals(1,spearman(x,y,TWO_SIDED,true).p());
        assertEquals(2.0/3,spearman(x,y,TWO_SIDED,false).p(),1e-14);
    }

    @Test void methodBoundaryMatchesR461() {
        for (int n : new int[]{2,9,10,1290,1291}) {
            var x = seq(n);
            assertEquals(n <= 9 ? PERMUTATION : n <= 1290 ? AS89 : SPEARMAN_T,
                    spearman(x,x,TWO_SIDED,true).inference());
        }
        assertEquals(NO_DF,spearman(seq(2),seq(2),LESS,false).inference());
        assertTrue(Double.isNaN(spearman(seq(2),seq(2),GREATER,false).p()));
    }

    @Test void missingPairsRemovedBeforeRankingAndTestingTies() {
        double[] x = {1,1,2,3}, y = {1,Double.NaN,2,3};
        var fit = spearman(x,y,TWO_SIDED,true);
        assertFalse(fit.ties());
        assertEquals(3,fit.n());
        assertEquals(1.0/3, fit.p());
        assertTrue(Double.isNaN(y[1]));
        assertArrayEquals(new double[]{1,1,2,3},x);
    }

    @Test void signedZeroAndOddTieBlocksTakeTheApproximation() {
        var x = new double[]{-0.0,0.0,0.0,1,2};
        var fit = spearman(x,seq(5),TWO_SIDED,true);
        assertEquals(SPEARMAN_T,fit.inference());
        assertTrue(fit.ties());
        assertEquals(Math.sqrt(.8),fit.estimate(),1e-15);
        assertEquals(fit,spearman(x,seq(5),TWO_SIDED,false));
    }

    @Test void pearsonIntervalAndConstantsHaveRBoundaries() {
        assertTrue(Double.isNaN(pearson(seq(3),seq(3),LESS,.9).lower()));
        var p = pearson(seq(4),new double[4],LESS,.9);
        assertEquals(CONSTANT,p.inference());
        assertEquals(-1,p.lower());
        assertTrue(Double.isNaN(p.upper()));
        assertTrue(Double.isNaN(p.p()));
        assertEquals(1,pearson(new double[4],seq(4),GREATER,.9).upper());
        assertEquals(CONSTANT,spearman(seq(4),new double[4],TWO_SIDED,true).inference());
    }

    @Test void largeOffsetsAndTails() {
        double[] x = {1e15,1e15+1,1e15+2,1e15+3,1e15+4};
        var fit = pearson(x,seq(5),TWO_SIDED,.95);
        assertEquals(1,fit.estimate());
        assertEquals(0,fit.p());
        assertEquals(Double.POSITIVE_INFINITY,fit.statistic());
        assertEquals(1,fit.lower());
        double[] y = seq(60);
        y[0] = 3;
        double p = pearson(seq(60),y,GREATER,.95).p();
        assertTrue(p > 0 && p < 1e-80);
    }

    @Test void refusesInvalidInputs() {
        assertThrows(IllegalArgumentException.class,()->pearson(seq(2),seq(2),LESS,.9));
        assertThrows(IllegalArgumentException.class,()->pearson(seq(3),seq(4),LESS,.9));
        assertThrows(IllegalArgumentException.class,()->pearson(seq(3),seq(3),LESS,1));
        assertThrows(IllegalArgumentException.class,()->spearman(seq(2),new double[]{1,Double.NaN},LESS,true));
        assertThrows(IllegalArgumentException.class,()->spearman(seq(2),new double[]{1,Double.POSITIVE_INFINITY},LESS,true));
    }
}
