/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.sequence;

import static org.junit.jupiter.api.Assertions.*;

import java.util.Arrays;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;

/** Numeric controls use stats::wilcox.test(x, y) with the R 4.6.1 defaults. */
final class SeuratWilcoxonTest {
    @Test
    void exactPermutationForUnequalGroupsWithAndWithoutTies() {
        checkPermutations(new double[]{4, -2, 1}, new double[]{7, 0, 3, 5, 2}, false);
        checkPermutations(new double[]{0, 0, 5}, new double[]{0, 0, 0, 1}, true);
        checkPermutations(new double[]{3}, new double[]{2, 2, 1, 0}, true);
        checkPermutations(new double[]{3, 3, 2, 2}, new double[]{1, 0, -1}, true);
    }

    @Test
    void smallerInclusiveTailCanOpposeTheDirectionOfTheStatistic() {
        double[] x = {0, 2}, y = {1, 1, 1, 1, 1, 2};
        // U = 5.5 < E(U) = 6, yet 17 of 28 allocations are <= U and only 13 are >= U.
        checkPermutations(x, y, true);
        check(x, y, 5.5, 13.0 / 14, true, true);
    }

    @Test
    void signedZeroIsOneTieBlock() {
        double[] x = {-0.0, 4}, y = {+0.0, 1, 1};
        checkPermutations(x, y, true);
        check(x, y, 3.5, 1, true, true);
    }

    @Test
    void adjacentRepresentableValuesRemainDistinct() {
        double up = Math.nextUp(1.0);
        double[] x = {Math.nextUp(up), up}, y = {1, 0, Math.nextDown(1.0)};
        checkPermutations(x, y, false);
        check(x, y, 6, 0.2, true, false);
    }

    @Test
    void constantGroupsSwitchFromExactProbabilityOneToUndefinedNormalTest() {
        checkPermutations(new double[3], new double[2], true);
        check(new double[49], new double[2], 49, 1, true, true);
        check(new double[50], new double[2], 50, Double.NaN, false, true);
        check(new double[2], new double[50], 50, Double.NaN, false, true);
    }

    @Test
    void fortyNinePerGroupStillUsesExactTailsEvenWithTies() {
        double[] x = range(1, 49), y = range(50, 98);
        check(x, y, 0, 7.8500291929632906e-29, true, false);
        check(y, x, 2401, 7.8500291929632906e-29, true, false);
        x = blocks(47, 2);
        y = blocks(37, 12);
        check(x, y, 955.5, 0.0074812226963425644, true, true);
        check(y, x, 1445.5, 0.0074812226963423267, true, true);
    }

    @Test
    void tiedUpperTailPreservesThePermutationMassNormalizationOrder() {
        var r = SeuratWilcoxon.test(blocks(0,10,7,17,15), blocks(17,7,11,14,0));
        assertEquals(1860.5, r.u());
        assertEquals(6.207530585111698e-7, r.p(), 2.3e-16);
    }

    @Test
    void fiftyOnEitherSideUsesTiedNormalVarianceAndContinuityCorrection() {
        double[] x = blocks(35, 10, 5), y = blocks(17, 10, 8);
        check(x, y, 672.5, 0.037847901319155018, false, true);
        check(y, x, 1077.5, 0.037847901319155053, false, true);
        check(range(1, 50), new double[]{25.5}, 25, 1, false, false);
    }

    @Test
    void extremeNormalTailPreservesR461DirectionalRounding() {
        double[] x = range(1, 50), y = range(51, 99);
        // R 4.6.1 takes 2 * min(pnorm(z), 1 - pnorm(z)). The second tail can round to zero.
        check(x, y, 0, 1.0374161851276741e-17, false, false);
        check(y, x, 2450, 0, false, false);
    }

    @Test
    void inputOrderAndSignedZerosSurviveBothTestModes() {
        double[] x = {4, 1, -0.0, 3}, y = {2, 5, +0.0, -1};
        double[] originalX = x.clone(), originalY = y.clone();
        SeuratWilcoxon.test(x, y);
        assertArrayEquals(originalX, x);
        assertArrayEquals(originalY, y);
        double[] large = IntStream.range(0, 50).mapToDouble(i -> (i * 17) % 50).toArray();
        double[] originalLarge = large.clone();
        SeuratWilcoxon.test(large, y);
        assertArrayEquals(originalLarge, large);
        assertArrayEquals(originalY, y);
    }

    @Test
    void rejectsEmptyOrNonfiniteGroupsOnEitherSide() {
        double[] valid = {2, 0, 1};
        for (double[] invalid : new double[][]{{}, {1, Double.NaN}, {Double.POSITIVE_INFINITY, 1},
                {2, Double.NEGATIVE_INFINITY, 3}}) {
            assertThrows(IllegalArgumentException.class, () -> SeuratWilcoxon.test(invalid, valid));
            assertThrows(IllegalArgumentException.class, () -> SeuratWilcoxon.test(valid, invalid));
        }
    }

    // Enumerate allocations of observation indices, keeping repetitions of a tied value
    // distinguishable. Count pairwise wins and half-wins directly, without pooled ranks.
    private static void checkPermutations(double[] x, double[] y, boolean ties) {
        double[] pool = Arrays.copyOf(x, x.length + y.length);
        System.arraycopy(y, 0, pool, x.length, y.length);
        double observed = wins(pool, (1 << x.length) - 1);
        int lower = 0, upper = 0, total = 0;
        for (int mask = 0; mask < (1 << pool.length); mask++) {
            if (Integer.bitCount(mask) != x.length) continue;
            double u = wins(pool, mask);
            if (u <= observed) lower++;
            if (u >= observed) upper++;
            total++;
        }
        double p = Math.min(1, 2.0 * Math.min(lower, upper) / total);
        check(x, y, observed, p, true, ties);
        check(y, x, x.length * y.length - observed, p, true, ties);
    }

    private static double wins(double[] pool, int mask) {
        double wins = 0;
        for (int i = 0; i < pool.length; i++) {
            if ((mask & (1 << i)) == 0) continue;
            for (int j = 0; j < pool.length; j++) {
                if ((mask & (1 << j)) != 0) continue;
                if (pool[i] > pool[j]) wins++;
                if (pool[i] == pool[j]) wins += 0.5;
            }
        }
        return wins;
    }

    private static void check(double[] x, double[] y, double u, double p, boolean exact, boolean ties) {
        var result = SeuratWilcoxon.test(x, y);
        assertEquals(u, result.u(), "first group U");
        assertEquals(exact, result.exact(), "null distribution");
        assertEquals(ties, result.ties(), "pooled ties");
        if (Double.isNaN(p)) assertTrue(Double.isNaN(result.p()), "undefined probability");
        else assertEquals(p, result.p(), p * 1e-12, "two-sided probability");
    }

    private static double[] range(int first, int last) {
        return IntStream.rangeClosed(first, last).asDoubleStream().toArray();
    }

    private static double[] blocks(int... sizes) {
        double[] values = new double[Arrays.stream(sizes).sum()];
        int start = 0;
        for (int value = 0; value < sizes.length; value++) {
            Arrays.fill(values, start, start + sizes[value], value);
            start += sizes[value];
        }
        return values;
    }
}
