/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

/** References from bioc/limma ff03542231827f39ebde6464cdbba0110e24364e
 * R/geneset-wilcox.R and R/rankSumTestWithCorrelation.R evaluated under R 4.6.1.
 */
final class LimmaRanksTest {
    private static final double[] X = {-4, -2, -2, -1, 0, 1, 1, 3, 5};
    private static final int[] SET = {0, 2, 8};

    @Test void ranksOnceOnTheTransformedUniverse() {
        double[] input = X.clone();
        LimmaRanks ranks = new LimmaRanks(input, "mixed", "auto");
        input[0] = 0;
        assertEquals("t", ranks.type());
        assertArrayEquals(new double[]{4, 2, 2, 1, 0, 1, 1, 3, 5}, ranks.transformed());
        ranks.transformed()[0] = 9;
        assertEquals(4, ranks.transformed()[0]);
        var r = ranks.test(SET);
        assertEquals("OK", r.status());
        assertEquals(7.5, r.meanRank());
        assertEquals(1.5, r.u());
        assertEquals(14.375, r.variance(), 1e-14);
        assertEquals(.03242684491968096, r.p(), 1e-14);
        assertEquals(r.greater(), r.p());
        assertEquals(Math.log(r.p()), r.logP(), 1e-13);
        assertEquals(r, ranks.test(new int[]{8, 0, 2}));
    }

    @Test void alternativesAndContinuityCorrection() {
        var up = new LimmaRanks(X, "greater", "auto");
        var down = new LimmaRanks(X, "less", "T");
        var both = new LimmaRanks(X, "two.sided", "t");
        assertEquals("up", up.alternative());
        assertEquals("down", down.alternative());
        assertEquals("either", both.alternative());
        assertEquals(4, down.transformed()[0]);
        var r = up.test(SET);
        assertEquals(11.5, r.u());
        assertEquals(14.75, r.variance(), 1e-14);
        assertEquals(.78263799963567848, r.p(), 2e-14);
        assertEquals(.30126850305265707, r.less(), 2e-14);
        assertEquals(r.less(), down.test(SET).p(), 1e-14);
        assertEquals(.60253700610531413, both.test(SET).p(), 2e-14);
    }

    @Test void signedZeroAndFoldedTies() {
        double[] values = {-0.0, 0.0, -1, 2};
        int[] set = {1, 3};
        assertEquals(.20710808912126252, new LimmaRanks(values, "up", "t").test(set).p(), 1e-14);
        assertEquals(.5, new LimmaRanks(values, "mixed", "t").test(set).p(), 1e-14);
    }

    @Test void noSmallSampleExactSwitch() {
        double[] values = IntStream.rangeClosed(1, 8).asDoubleStream().toArray();
        var ranks = new LimmaRanks(values, "mixed", "auto");
        assertEquals("f", ranks.type());
        assertEquals(.033376507584817257, ranks.test(new int[]{6, 7}).p(), 1e-14);
        assertThrows(IllegalArgumentException.class, () -> new LimmaRanks(values, "greater", "auto"));
        assertThrows(IllegalArgumentException.class, () -> new LimmaRanks(new double[]{-1, 0}, "either", "auto"));
        assertThrows(IllegalArgumentException.class, () -> new LimmaRanks(X, "less", "F"));
        assertEquals(.066753015169634514,
                new LimmaRanks(values, "either", "t").test(new int[]{6, 7}).p(), 1e-14);
    }

    @Test void doubledTailAboveOneIsReportedVerbatim() {
        var r = new LimmaRanks(new double[]{-3, -1, 0, 1, 3}, "either", "auto").test(new int[]{0, 4});
        assertEquals(.61358500365777624, r.less(), 1e-14);
        assertEquals(r.less(), r.greater());
        assertEquals(1.22717000731555248, r.p(), 1e-14);
        assertEquals(Math.log(r.p()), r.logP(), 1e-14);
        assertEquals("P_ABOVE_ONE", r.status());
    }

    @Test void degenerateComparisons() {
        var ranks = new LimmaRanks(X, "up", "t");
        var empty = ranks.test(new int[0]);
        assertTrue(Double.isNaN(empty.meanRank()));
        assertEquals("EMPTY", empty.status());
        assertEquals(1, empty.p());
        var full = ranks.test(IntStream.range(0, X.length).toArray());
        assertEquals(5, full.meanRank());
        assertEquals("FULL", full.status());
        assertEquals(0, full.logP());
        var same = new LimmaRanks(new double[]{-2, 2, 2, 2}, "mixed", "auto").test(new int[]{0});
        assertEquals("CONSTANT", same.status());
        assertEquals(1, same.p());
        var both = new LimmaRanks(new double[]{2, 2, 2, 2}, "either", "t").test(new int[]{1});
        assertEquals("CONSTANT_P_ABOVE_ONE", both.status());
        assertEquals(2, both.p());
        assertEquals(Math.log(2), both.logP());
    }

    @Test void standaloneRankSumCorrelationAndDf() {
        var profile = new LimmaRanks(X, "up", "t");
        var r = profile.test(SET, .2, 7);
        assertEquals(.32693526510693016, r.less(), 2e-12);
        assertEquals(.74741583730243422, r.greater(), 2e-12);
        assertEquals(Math.log(r.p()), r.logP(), 2e-12);
        var negative = profile.test(SET, -.1, Double.POSITIVE_INFINITY);
        assertEquals(.28970067360138829, negative.less(), 1e-13);
        assertEquals(.79712306302290614, negative.greater(), 1e-13);
        assertEquals(profile.test(new int[]{0}), profile.test(new int[]{0}, .4, Double.POSITIVE_INFINITY));
    }

    @Test void tinyTailAndLogUnderflow() {
        var small = upperHalf(1000);
        double reference = 2.9281214567498033e-165;
        assertEquals(reference, small.p(), 3e-12 * reference);
        assertEquals(-378.85217926764841, small.logP(), 2e-12);
        var under = upperHalf(2000);
        assertEquals("UNDERFLOW", under.status());
        assertEquals(0, under.p());
        assertEquals(-754.19965183864974, under.logP(), 2e-12);
    }

    private static LimmaRanks.Result upperHalf(int n) {
        return new LimmaRanks(IntStream.rangeClosed(1, n).asDoubleStream().toArray(), "mixed", "auto")
                .test(IntStream.range(n/2, n).toArray());
    }

    @Test void invalidInputs() {
        assertThrows(IllegalArgumentException.class, () -> new LimmaRanks(new double[0], "up", "t"));
        for (double x : new double[]{Double.NaN, Double.POSITIVE_INFINITY, Double.NEGATIVE_INFINITY})
            assertThrows(IllegalArgumentException.class, () -> new LimmaRanks(new double[]{x}, "mixed", "auto"));
        assertThrows(IllegalArgumentException.class, () -> new LimmaRanks(X, "test", "auto"));
        assertThrows(IllegalArgumentException.class, () -> new LimmaRanks(X, "up", "bad"));
        var ranks = new LimmaRanks(X, "up", "auto");
        for (int[] invalid : new int[][]{{0, 0}, {-1}, {X.length}})
            assertThrows(IllegalArgumentException.class, () -> ranks.test(invalid));
        assertThrows(IllegalArgumentException.class, () -> ranks.test(SET, 1.1, 10));
        assertThrows(IllegalArgumentException.class, () -> ranks.test(SET, Double.NaN, 10));
        assertThrows(IllegalArgumentException.class, () -> ranks.test(SET, 0, 0));
    }
}
