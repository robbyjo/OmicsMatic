/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

final class LimmaSamplingTest {
    private static double[] scores() {
        return new double[]{-3.5,-2,0,0,1,2,2,4.5,5,7,10,11,12};
    }

    @Test void consecutiveSetsMatchOriginalLimmaWithOneSeed() {
        // limma 3.46 geneset-wilcox.R in R 4.6.1, MT/Inversion/Rejection,
        // set.seed(27), type="t", ranks.only=FALSE. R uses one-based indices.
        double[] x = scores();
        int[] first = {9,7,2};
        var stream = new LimmaSampling(27);
        assertEquals(252.0/500, stream.test(x,first,false,499));
        assertEquals(20.0/250, stream.test(Arrays.stream(x).map(v -> -v).toArray(),
                new int[]{3,2,5,6},false,249)); // down
        assertEquals(254.0/500, stream.test(x,first,false,499));
        assertEquals(442.0/1000, stream.test(Arrays.stream(x).map(Math::abs).toArray(),
                new int[]{0,4,8,10},false,999)); // mixed
        assertEquals(153.0/700, stream.test(x,new int[]{9,11,2},true,699));
        assertEquals(319.0/500, stream.test(x,new int[]{0,1},true,499));
        assertEquals(95.0/101, stream.test(x,new int[]{1},false,100));
        assertEquals(1.0, stream.test(x,IntStream.range(0,x.length).toArray(),false,12));
        assertEquals(91.0/101, stream.test(x,new int[]{1},false,100));
        assertArrayEquals(scores(),x);
        assertArrayEquals(new int[]{9,7,2},first);
        assertEquals(252.0/500, new LimmaSampling(27).test(x,first,false,499));
    }

    @Test void tiesAreInclusiveAndConstantSetsConsumeDraws() {
        var stream = new LimmaSampling(7);
        assertEquals(1.0, stream.test(new double[]{2,2,2,2,2},new int[]{0,1},false,199));
        assertEquals(74.0/100, stream.test(new double[]{1,1,1,2,2},new int[]{0,3},false,99));
        assertEquals(95.0/301, new LimmaSampling(23).test(
                new double[]{1.7,2.4,1.2,-1,-1,1.7,2.4,1.2},new int[]{7,6},false,300));
    }

    @Test void plusOneProtectsEmptyTailAndNegativeSeedsAreValid() {
        assertEquals(1.0/5, new LimmaSampling(5).test(
                IntStream.rangeClosed(1,10).asDoubleStream().toArray(),new int[]{7,8,9},false,4));
        assertEquals(439.0/500, new LimmaSampling(-41).test(scores(),new int[]{0,2,9},true,499));
    }

    @Test void rejectionStreamAcrossSixteenBitBoundary() {
        double[] x = IntStream.rangeClosed(1,65537).asDoubleStream().toArray();
        assertEquals(19.0/100, new LimmaSampling(4).test(x,new int[]{65536,0,65535},false,99));
    }

    @Test void sparseSampleIntBranchPreservesTheNextDrawSequence() {
        var stream = new LimmaSampling(58);
        double[] x = IntStream.rangeClosed(1,10_000_001).asDoubleStream().toArray();
        assertEquals(98.0/200, stream.test(x,new int[]{0,5_000_000,10_000_000},false,199));
        assertEquals(129.0/200, stream.test(new double[]{1,2,3,4},new int[]{0,3},false,199));
    }

    @Test void extremeFiniteStatisticsDoNotOverflowTheMean() {
        double m = Double.MAX_VALUE;
        assertEquals(1.0, new LimmaSampling(27).test(new double[]{m,m,m},new int[]{0,2},false,99));
    }

    @Test void invalidInputsAndEmptySetsDoNotPerturbTheStream() {
        assertThrows(IllegalArgumentException.class, () -> new LimmaSampling(Integer.MIN_VALUE));
        var stream = new LimmaSampling(27);
        assertThrows(IllegalArgumentException.class,
                () -> stream.test(new double[]{10},new int[]{0},false,10));
        for (int[] bad : new int[][]{{-1},{13},{2,2}})
            assertThrows(IllegalArgumentException.class, () -> stream.test(scores(),bad,false,10));
        for (double bad : new double[]{Double.NaN,Double.NEGATIVE_INFINITY,Double.POSITIVE_INFINITY})
            assertThrows(IllegalArgumentException.class,
                    () -> stream.test(new double[]{0,bad},new int[]{0},false,10));
        assertThrows(IllegalArgumentException.class, () -> stream.test(scores(),new int[]{0},false,0));
        assertEquals(1.0, stream.test(scores(),new int[0],false,10));
        assertEquals(252.0/500, stream.test(scores(),new int[]{9,7,2},false,499));
    }
}
