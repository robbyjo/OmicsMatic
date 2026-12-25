/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.function.Consumer;

/** Ordered balanced shuffles shared by nominal tests and reporter precision intervals. */
record PerseusBalanced(int repetitions, int seed, boolean exhaustive) {
    private static final int LIMIT = 100_000;

    PerseusBalanced {
        if (repetitions < 1 || repetitions > LIMIT)
            throw new IllegalArgumentException("Use 1 to 100000 permutations");
    }

    static PerseusBalanced sampled(int repetitions, int seed) {
        return new PerseusBalanced(repetitions, seed, false);
    }

    static PerseusBalanced all(int[][] groups) {
        return new PerseusBalanced(count(groups), 0, true);
    }

    private static int count(int[][] groups) {
        int count = multiplyFactorial(1, groups.length);
        for (int[] group : groups) count = multiplyFactorial(count, group.length);
        return count;
    }

    private static int multiplyFactorial(int count, int size) {
        for (int i = 2; i <= size; i++) {
            if (count > LIMIT / i)
                throw new IllegalArgumentException("Too many balanced permutations to enumerate (limit 100000). "
                        + "Use a numeric --permutations count and the required seed options.");
            count *= i;
        }
        return count;
    }

    void check(int rows) {
        if ((long) rows * repetitions > 100_000_000L)
            throw new IllegalArgumentException("Use at most 100 million permuted rows. "
                    + "Choose fewer numeric permutations and supply the required seeds.");
    }

    void forEach(int[][] groups, boolean anova, Consumer<int[][]> consume) {
        if (!exhaustive) {
            var stream = new PerseusStatistics.Draws(seed);
            for (int i = 0; i < repetitions; i++) {
                var draws = anova ? new PerseusStatistics.Draws(seed + i) : stream;
                consume.accept(draws.balance(groups));
            }
            return;
        }
        if (repetitions != count(groups)) throw new IllegalArgumentException("Permutation count disagrees with groups");
        for (int path = 0; path < repetitions; path++) {
            int[] order = new int[groups.length];
            Arrays.setAll(order, i -> i);
            int remaining = unrank(order, path);
            int[][] shuffled = new int[groups.length][];
            for (int i = 0; i < groups.length; i++) {
                shuffled[i] = groups[i].clone();
                remaining = unrank(shuffled[i], remaining);
            }
            consume.accept(deal(groups, order, shuffled));
        }
    }

    // Each successive digit chooses one remaining item, just like a Fisher-Yates swap.
    // The quotient indexes the next source group. Equal allocations retain their weights.
    private static int unrank(int[] values, int rank) {
        for (int i = 0; i + 1 < values.length; i++) {
            int radix = values.length - i;
            int j = i + rank % radix;
            int v = values[i];
            values[i] = values[j];
            values[j] = v;
            rank /= radix;
        }
        return rank;
    }

    static int[][] deal(int[][] groups, int[] order, int[][] shuffled) {
        int n = groups.length;
        int[] used = new int[n];
        int[][] result = new int[n][];
        for (int i = 0; i < n; i++) result[i] = new int[groups[i].length];
        int slot = 0;
        for (int group : order) {
            for (int sample : shuffled[group]) {
                while (used[slot] == result[slot].length) slot = (slot + 1) % n;
                result[slot][used[slot]++] = sample;
                slot = (slot + 1) % n;
            }
        }
        return result;
    }
}
