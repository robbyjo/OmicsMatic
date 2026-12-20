/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.stats;

import java.math.BigInteger;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class FisherTablesTest {
    private static FisherTables.Result exact(int[][] t) {
        return FisherTables.test(t,FisherTables.DEFAULT_WORK);
    }

    @Test void binaryWeightsIncludeOppositeTailAndTies() {
        var r=exact(new int[][]{{1,9},{11,3}});
        assertEquals(0.0027594561852200836,r.probability(),1e-17);
        assertEquals(BigInteger.valueOf(10*364),r.observed());
        assertEquals(BigInteger.valueOf(2*(10*364+91)),r.tail());
        assertEquals(BigInteger.valueOf(2704156),r.denominator());
        assertEquals(0,r.states());
        assertEquals(Math.log(r.probability()),r.logProbability(),1e-14);
    }

    @Test void naturalLogsRemainAvailableAfterUnderflow() {
        var r=exact(new int[][]{{1000,0},{0,1000}});
        assertEquals(BigInteger.TWO,r.tail());
        assertEquals(BigInteger.ONE,r.observed());
        assertEquals(0.0,r.probability());
        assertEquals(0.0,r.observedProbability());
        assertTrue(Double.isFinite(r.logObservedProbability()));
        assertEquals(Math.log(2),r.logProbability()-r.logObservedProbability(),1e-12);
    }

    @Test void nearTieIsMoreProbableAndExcluded() {
        var r=exact(new int[][]{{3163,3161},{3163,3163}});
        assertEquals(0.9858149645345377,r.probability(),1e-15);
        assertTrue(r.denominator().subtract(r.tail()).compareTo(r.observed())>0);
    }

    @Test void labelledPermutationsRemainDistinctWhenStatesCoincide() {
        var r=exact(new int[][]{{1,0,0},{0,1,0},{0,0,1}});
        assertEquals(BigInteger.ONE,r.observed());
        assertEquals(BigInteger.valueOf(6),r.denominator());
        assertEquals(r.denominator(),r.tail());
        assertEquals(0.0,r.logProbability());
        assertEquals(3,r.states());
        assertEquals(1,r.collapsed());
    }

    @Test void transposedPermutedAndPaddedTablesKeepBothProbabilities() {
        int[][] x={{40,25,34},{80,57,52}};
        var r=exact(x);
        assertEquals(0.4485269923694128,r.probability(),1e-15);
        assertTrue(Arrays.deepEquals(new int[][]{{40,25,34},{80,57,52}},x));
        var s=exact(new int[][]{{52,0,34},{0,0,0},{80,0,40},{57,0,25}});
        assertEquals(r.probability(),s.probability());
        assertEquals(r.observedProbability(),s.observedProbability());
        assertTrue(s.states()>0 && s.collapsed()>0);
    }

    @Test void sparseFiveCategoryTableHonorsTheExactWorkBoundary() {
        int[][] x={{23,40,9,2,1},{56,92,14,0,0}};
        var r=exact(x);
        assertEquals(0.1156730928569892,r.probability(),1e-15);
        assertEquals(r,FisherTables.test(x,r.work()));
        assertThrows(FisherTables.Limit.class,()->FisherTables.test(x,r.work()-1));
    }

    @Test void invalidTablesAndOversizedJobsAreDistinctFailures() {
        assertThrows(IllegalArgumentException.class,()->exact(null));
        assertThrows(IllegalArgumentException.class,()->exact(new int[][]{{1,2},null}));
        assertThrows(IllegalArgumentException.class,()->exact(new int[][]{{1,2},{3}}));
        assertThrows(IllegalArgumentException.class,()->exact(new int[][]{{1,2},{3,-1}}));
        assertThrows(IllegalArgumentException.class,()->exact(new int[][]{{0,2},{0,1}}));
        assertThrows(IllegalArgumentException.class,()->FisherTables.test(new int[2][2],0));
        assertThrows(FisherTables.Limit.class,()->exact(new int[][]{{1,1},{1,Integer.MAX_VALUE}}));
        assertThrows(FisherTables.Limit.class,()->exact(new int[2][129]));
    }
}
