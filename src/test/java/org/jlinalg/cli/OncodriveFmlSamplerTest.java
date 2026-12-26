/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.Arrays;
import java.util.List;
import org.jlinalg.cli.OncodriveFmlSampler.Input;
import org.jlinalg.cli.OncodriveFmlSampler.Result;
import org.jlinalg.stats.NumpyRandomState;
import org.junit.jupiter.api.Test;
import static org.jlinalg.cli.OncodriveFmlSampler.run;
import static org.junit.jupiter.api.Assertions.*;

class OncodriveFmlSamplerTest {
    // Numeric controls computed with NumPy 2.3.5 RandomState (int64 seeds) and an
    // independent integer POSIX recurrence with hand-computed Walker tables.
    private static Input job(String name, long seed, int width, double mean) {
        double[] observed = new double[width];
        Arrays.fill(observed, mean);
        return new Input(name, seed, observed, new double[]{5, 0, -2, 1}, new double[]{.125, .25, .125, .5});
    }

    @Test void cdfUsesRightInsertionAndCountsTiesInBothTails() throws IOException {
        double boundary = 0.5488135039273248; // First RandomState(0) uniform.
        var exact = new Input("boundary", 0, new double[]{1}, new double[]{0, 0, 2},
                new double[]{boundary, 0, 1 - boundary});
        var master = new NumpyRandomState(7);
        assertEquals(List.of(new Result(1, 1, 0)), run(List.of(exact), master, 1, 1, 1, 1));
        assertEquals(List.of(new Result(37, 8, 30)), run(List.of(job("ties", 177, 3, 2)), master, 37, 37, 1, 1));
        assertEquals(new NumpyRandomState(7).nextInt(), master.nextInt());
    }

    @Test void pairwiseReductionPreservesExactEquality() throws IOException {
        // The observed pairwise sum is 4. A sequential left fold would give 5.
        var input = new Input("cancellation", 22, new double[]{1e16, 1, -1e16, 1, 1, 1, 1, 1},
                new double[]{.5}, new double[]{1});
        assertEquals(List.of(new Result(8, 8, 8)), run(List.of(input), new NumpyRandomState(88), 8, 80, 8, 1));
    }

    @Test void adaptiveRoundsRespectJobOrderAndCountOnlyPositiveHitsForStopping() throws IOException {
        var master = new NumpyRandomState(12345);
        long[] seeds = {3992670690L, 3823185381L, 1358822685L, 561383553L};
        for (long seed : seeds) assertEquals(seed, Integer.toUnsignedLong(master.nextInt()));
        var jobs = List.of(job("Z", seeds[0], 3, 3), job("B", seeds[1], 2, 4),
                job("M", seeds[2], 4, 0), job("A", seeds[3], 1, -2));
        var cursor = jobs.iterator();
        var results = run(() -> cursor, master, 9, 287, 9, 1);
        assertEquals(List.of(new Result(287, 6, 281), new Result(287, 2, 285),
                new Result(90, 77, 18), new Result(9, 9, 1)), results);
        assertEquals(2285257250L, Integer.toUnsignedLong(master.nextInt()));
    }

    @Test void initialPartitionRemainderGetsItsOwnSeedEvenWhenAdaptiveWorkIsOff() throws IOException {
        // Width 31 gives a NumPy block of 33,333 and Walker blocks of 33,333, 33,333 and 2.
        var master = new NumpyRandomState(91);
        var results = run(List.of(job("chunk", 300, 31, 1)), master, 100001, 100001, 0, 1);
        assertEquals(List.of(new Result(100001, 36073, 67510)), results);
        assertEquals(2053341394L, Integer.toUnsignedLong(master.nextInt()));
    }

    @Test void donorChangesSidesAndExclusiveMasterLimitIsRejected() throws IOException {
        // Scaled cutoffs after Walker allocation: .3125, 1, .4375, .3125, .875.
        double[] probabilities = {1./16, 5./16, 4./16, 1./16, 5./16};
        var before = probabilities.clone();
        var input = new Input("alias", 9, new double[]{6, 6}, new double[]{2, 4, 6, 8, 10}, probabilities);
        var master = new NumpyRandomState(1) {
            int calls;
            @Override public int nextInt() { return switch (calls++) {
                case 0 -> -1;
                case 1 -> 0;
                default -> throw new AssertionError("Extra master draw");
            }; }
        };
        assertEquals(List.of(new Result(50, 26, 29)), run(List.of(input), master, 5, 50, 1, 1));
        assertEquals(2, master.calls);
        assertArrayEquals(before, probabilities);
    }

    @Test void malformedProbabilitiesAndIteratorFailureDoNotReturnPartialResults() throws IOException {
        var master = new NumpyRandomState(1);
        for (double[] p : List.of(new double[]{.1, .3}, new double[]{-.1, 1.1},
                new double[]{Double.NaN, 1}, new double[]{1})) {
            var bad = new Input("bad", 0, new double[]{1}, new double[]{1, 2}, p);
            assertThrows(IOException.class, () -> run(List.of(bad), master, 2, 2, 1, 1));
        }
        var cause = new IOException("interrupted input");
        assertSame(cause, assertThrows(IOException.class, () -> run(() -> {
            throw new UncheckedIOException(cause);
        }, master, 2, 2, 1, 1)));
        assertTrue(run(List.of(), master, 2, 2, 1, 1).isEmpty());
    }
}
