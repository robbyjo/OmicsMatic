/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;
import static org.jlinalg.cli.PerseusStatistics.*;

class PerseusStatisticsTest {
    private static final int[][] TWO={{0,1,2},{3,4,5}};
    private static final double[] ROW={1,2,3,4,5,6};
    private static final double EPS=1e-12;

    @Test void independentlyCheckedSubtractiveStream() {
        var stream=new Draws(7);
        for (double d:new double[]{0.9549551944201929,-0.3003838719294502,-0.41934748031993935,
                0.15073360211867332,1.4397364197826676,-1.0915672679574027,0.157898781534626,0.1528296966640794})
            assertEquals(d,stream.nextGaussian(),EPS);
    }
    @Test void rejectsOutOfRangeSeed() {
        assertThrows(IllegalArgumentException.class,()->new Draws(1L<<32));
    }
    @Test void balancedShufflesMatchDotNetDraws() {
        var stream=new Draws(7);
        assertArrayEquals(new int[][]{{1,0,3},{2,4,5}},stream.balance(TWO));
        assertArrayEquals(new int[][]{{5,4,1},{3,2,0}},stream.balance(TWO));
        assertArrayEquals(new int[][]{{4,5,2},{3,1,0}},stream.balance(TWO));
        assertArrayEquals(new int[][]{{0,1,2},{3,4,5}},TWO);
    }
    @Test void unequalGroupsRetainTheirSizesAndAllSamples() {
        int[][] groups={{0,1},{2,3,4},{5,6,7,8}};
        assertArrayEquals(new int[][]{{7,5},{6,4,3},{8,2,1,0}},new Draws(0).balance(groups));
        assertArrayEquals(new int[][]{{2,8},{3,7,5},{4,6,0,1}},new Draws(1).balance(groups));
    }
    @Test void twoSidedAndShiftedTails() {
        var t=two(ROW,TWO[0],TWO[1],false,0.1);
        assertEquals(-3,t.difference(),EPS);
        assertEquals(-3.674234614174767,t.statistic(),EPS);
        assertEquals(0.0213116411287569,t.p(),EPS);
        assertEquals(-3.273334633679967,t.adjusted(),EPS);
        assertEquals(0.0306926307464553,t.adjustedP(),EPS);
    }
    @Test void anovaAndShiftedTails() {
        var f=anova(new double[]{1,2,3,4,5,6,7,8,9},new int[][]{{0,1,2},{3,4,5},{6,7,8}},0.1);
        assertEquals(27,f.statistic(),EPS);
        assertEquals(0.001,f.p(),EPS);
        assertEquals(23.5515500937781,f.adjusted(),EPS);
        assertEquals(0.00144242792843625,f.adjustedP(),EPS);
    }
    @Test void degenerateRowsReturnNullTest() {
        var x=new double[]{2,2,2,7,7,7};
        assertEquals(1,two(x,TWO[0],TWO[1],false,0.1).p());
        assertEquals(1,anova(x,TWO,0.1).adjustedP());
    }
    @Test void permutedTiesUseTheWholeObservedBlock() {
        var x=new double[]{1,1,1,1,1,1};
        var r=permutation(new double[][]{x,x,ROW},TWO,false,0,5,7);
        assertArrayEquals(new double[]{1,1,0},r.q());
        assertArrayEquals(new boolean[]{false,false,true},r.selected());
    }
    @Test void identicalScoresInDifferentOrdersAgree() {
        var x=new double[]{5,6,7,1,2,3};
        var r=permutation(new double[][]{x,ROW,x},TWO,true,0,51,0);
        var s=permutation(new double[][]{ROW,x,x},TWO,true,0,51,0);
        assertEquals(r.q()[0],s.q()[1]);
        assertEquals(r.q()[1],s.q()[0]);
    }
    @Test void excessivePermutationCountRejectedBeforeWork() {
        assertThrows(IllegalArgumentException.class,()->permutation(new double[][]{ROW},TWO,false,0,100001,7));
    }
}
