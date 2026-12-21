/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class LdscMatchedSamplerTest {
    // Targets 0, 2, 4, 6, 8 span four strata. Index 10 is deliberately ineligible.
    private final double[] maf = {.1,.5,.02,.09, .1,.2,.02,.04, .49,.4,.5,.2, .01,.33,.5,.07};
    private final long[] bp = {100,100,20,40, 100,160,100,101, 0,50,210,100, 1,200,0,100};
    private final boolean[] target = new boolean[maf.length];
    private final boolean[] pool = new boolean[maf.length];
    private final double[] mafCuts = {.1};
    private final long[] distanceCuts = {100};

    LdscMatchedSamplerTest() {
        for (int i = 0; i < maf.length; i++) {
            target[i] = i <= 8 && i % 2 == 0;
            pool[i] = !target[i] && i != 10;
        }
    }

    private int[][] sample(int repeats, long seed) throws IOException {
        return LdscMatchedSampler.draw(maf, bp, target, pool, mafCuts, distanceCuts, repeats, seed);
    }

    @Test void cutEqualityGoesToUpperBinIncludingLargeIntegerDistances() {
        double[] m = {.05,.1,.45};
        assertEquals(0, LdscMatchedSampler.bin(m, Math.nextDown(.05)));
        assertEquals(1, LdscMatchedSampler.bin(m, .05));
        assertEquals(2, LdscMatchedSampler.bin(m, .1));
        assertEquals(3, LdscMatchedSampler.bin(m, .5));
        long[] d = {1,100,9_007_199_254_740_993L};
        assertEquals(0, LdscMatchedSampler.bin(d, 0));
        assertEquals(1, LdscMatchedSampler.bin(d, 1));
        assertEquals(2, LdscMatchedSampler.bin(d, d[2] - 1));
        assertEquals(3, LdscMatchedSampler.bin(d, d[2]));
        assertEquals(3, LdscMatchedSampler.bin(d, Long.MAX_VALUE));
    }

    @Test void reproducesIndependentSeededDrawsAndPreservesInputs() throws Exception {
        var m = maf.clone();
        var d = bp.clone();
        var t = target.clone();
        var p = pool.clone();
        int[][] draws = sample(100, 147);
        // Independent 48-bit LCG replay with explicit control lists and a fresh pool each repeat.
        assertEquals(100, draws.length);
        assertArrayEquals(new int[]{11,12,1,7,14}, draws[0]);
        assertArrayEquals(new int[]{13,3,11,15,9}, draws[1]);
        assertArrayEquals(new int[]{13,12,5,7,14}, draws[2]);
        assertArrayEquals(new int[]{1,3,11,15,9}, draws[3]);
        assertTrue(Arrays.deepEquals(draws, sample(100, 147)));
        assertFalse(Arrays.deepEquals(draws, sample(100, 148)));
        assertArrayEquals(m, maf);
        assertArrayEquals(d, bp);
        assertArrayEquals(t, target);
        assertArrayEquals(p, pool);
    }

    @Test void samplesOrderedPairsUniformlyWithinJointStrataWithoutReuse() throws Exception {
        int[][] draws = sample(10_000, 147);
        int[][] pairs = new int[maf.length][maf.length];
        for (int[] row : draws) {
            assertEquals(5, row.length);
            for (int t = 0; t < row.length; t++) {
                int index = row[t];
                assertTrue(pool[index]);
                assertEquals(maf[2*t] >= .1, maf[index] >= .1);
                assertEquals(bp[2*t] >= 100, bp[index] >= 100);
                for (int j = 0; j < t; j++) assertNotEquals(row[j], index);
            }
            pairs[row[0]][row[2]]++;
        }
        // Four eligible controls for these two targets yield twelve equally probable ordered pairs.
        int[] eligible = {1,5,11,13};
        double expected = draws.length / 12.0;
        double chiSquare = 0;
        for (int a : eligible) for (int b : eligible) if (a != b) {
            double error = pairs[a][b] - expected;
            chiSquare += error * error / expected;
        }
        assertTrue(chiSquare < 40, "Uneven frequencies of ordered control pairs, chi-square " + chiSquare);
    }

    @Test void neverWidensAStratumOrReusesItsOnlyControl() {
        pool[5] = pool[11] = pool[13] = false;
        var error = assertThrows(IOException.class, () -> sample(100, 1));
        assertTrue(error.getMessage().contains("Need 2, available 1"));
    }

    @Test void supportsSingleStratumAndExactCapacityAcrossRepeats() throws Exception {
        int[][] draws = LdscMatchedSampler.draw(new double[]{.2,.1,.01,.5}, new long[]{0,4,42,1},
                new boolean[]{true,false,true,false}, new boolean[]{false,true,false,true},
                new double[0], new long[0], 100, Long.MIN_VALUE);
        for (int[] row : draws) {
            assertTrue(row[0] == 1 && row[1] == 3 || row[0] == 3 && row[1] == 1);
        }
    }

    @Test void rejectsOverlapEmptySelectionAndMismatchedAxes() {
        pool[2] = true;
        assertThrows(IOException.class, () -> sample(1, 0));
        pool[2] = false;
        assertThrows(IOException.class, () -> LdscMatchedSampler.draw(maf, new long[1], target, pool,
                mafCuts, distanceCuts, 1, 0));
        assertThrows(IOException.class, () -> LdscMatchedSampler.draw(maf, bp, target, null,
                mafCuts, distanceCuts, 1, 0));
        Arrays.fill(target, false);
        assertThrows(IOException.class, () -> sample(1, 0));
        target[0] = true;
        Arrays.fill(pool, false);
        assertThrows(IOException.class, () -> sample(1, 0));
    }

    @Test void rejectsInvalidPanelValuesAndCutPoints() {
        for (double value : new double[]{Double.NaN, Double.NEGATIVE_INFINITY, 0, -.01, .5000001}) {
            maf[10] = value;
            assertThrows(IOException.class, () -> sample(1, 42));
        }
        maf[10] = .5;
        bp[10] = -1;
        assertThrows(IOException.class, () -> sample(1, 42));
        bp[10] = 0;
        for (double[] bad : new double[][]{{0},{.5},{.1,.1},{.3,.1},{Double.NaN},{Double.POSITIVE_INFINITY}})
            assertThrows(IOException.class, () -> LdscMatchedSampler.draw(maf, bp, target, pool,
                    bad, distanceCuts, 1, 42));
        for (long[] bad : new long[][]{{0},{-1},{10,10},{500,5}})
            assertThrows(IOException.class, () -> LdscMatchedSampler.draw(maf, bp, target, pool,
                    mafCuts, bad, 1, 42));
    }

    @Test void enforcesRepeatAndOutputLimitsBeforeMaterializingDraws() {
        for (int repeats : new int[]{-1,0,10_001})
            assertThrows(IOException.class, () -> sample(repeats, 1));
        int n = 5001;
        double[] m = new double[2*n];
        Arrays.fill(m, .25);
        boolean[] t = new boolean[2*n], p = new boolean[2*n];
        Arrays.fill(t, 0, n, true);
        Arrays.fill(p, n, 2*n, true);
        var error = assertThrows(IOException.class, () -> LdscMatchedSampler.draw(m, new long[2*n], t, p,
                new double[0], new long[0], 10_000, 1));
        assertTrue(error.getMessage().contains("50000000"));
    }
}
