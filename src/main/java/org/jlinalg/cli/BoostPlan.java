/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.SplittableRandom;

/** Validation splits for numeric classification tables. */
final class BoostPlan {
    private BoostPlan() {}

    private static final int MAX_FITS = 10_000;
    private static final int MAX_INDICES = 50_000_000;

    /** One-based fit identifiers and sorted, zero-based input row positions. */
    record Split(int repeat, int fold, int member, int[] train, int[] test) {
        Split {
            train = train.clone();
            test = test.clone();
        }
        @Override public int[] train() { return train.clone(); }
        @Override public int[] test() { return test.clone(); }
    }

    /**
     * Draw a new control sample without replacement per repeat. A fold holds out
     * exactly ratio controls per held-out case, even for unequal fold sizes.
     * All members share the test set and train on the same remaining cases.
     */
    static List<Split> balanced(int[] y, int positive, int folds, int repeats, int ratio, long seed)
            throws IOException {
        int[] sizes = counts(y);
        if (sizes.length != 2 || (positive != 0 && positive != 1))
            throw new IOException("Balanced ensembles require two classes and a valid positive class");
        int n = sizes[positive];
        if (folds < 2 || folds > n)
            throw new IOException("Choose at least two folds and at most one fold per positive row");
        if (repeats < 1 || ratio < 1)
            throw new IOException("Choose positive repeat and control ratio counts");
        if ((long) n * ratio > sizes[1 - positive])
            throw new IOException("Reduce the ratio or supply enough distinct controls for every case");
        if ((long) folds * repeats > MAX_FITS / ratio)
            throw new IOException("Reduce folds, repeats or ratio to at most 10000 validation fits");
        // Each sampled row is tested once per member. Each training case has
        // one control per member in each of its folds - 1 training partitions.
        long indices = (1L + ratio + 2L * (folds - 1)) * n * ratio * repeats;
        if (indices > MAX_INDICES)
            throw new IOException("Reduce folds, repeats, ratio or rows to at most 50000000 planned row indices");

        int[][] groups = groupRows(y, sizes);
        int[] cases = groups[positive], controls = groups[1 - positive];
        var random = new SplittableRandom(seed);
        var plan = new ArrayList<Split>(folds * repeats * ratio);
        for (int repeat = 1; repeat <= repeats; repeat++) {
            shufflePrefix(cases, n, random);
            shufflePrefix(controls, ratio * n, random);
            int start = 0;
            for (int fold = 1; fold <= folds; fold++) {
                int held = n / folds + (fold <= n % folds ? 1 : 0);
                int end = start + held;
                int[] test = new int[(1 + ratio) * held];
                System.arraycopy(cases, start, test, 0, held);
                System.arraycopy(controls, start * ratio, test, held, held * ratio);
                Arrays.sort(test);

                int remaining = n - held;
                int[] pool = new int[remaining * ratio];
                System.arraycopy(controls, 0, pool, 0, start * ratio);
                System.arraycopy(controls, end * ratio, pool, start * ratio, (n - end) * ratio);
                shufflePrefix(pool, pool.length, random);
                for (int member = 1; member <= ratio; member++) {
                    int[] train = new int[2 * remaining];
                    System.arraycopy(cases, 0, train, 0, start);
                    System.arraycopy(cases, end, train, start, n - end);
                    System.arraycopy(pool, (member - 1) * remaining, train, remaining, remaining);
                    Arrays.sort(train);
                    plan.add(new Split(repeat, fold, member, train, test));
                }
                start = end;
            }
        }
        return List.copyOf(plan);
    }

    /** Round up the total test size, keeping at least one row per class on each side. */
    static List<Split> holdout(int[] y, double fraction, long seed) throws IOException {
        if (!(fraction > 0 && fraction < 1))
            throw new IOException("Choose a test fraction strictly between zero and one");
        int[] sizes = counts(y);
        int target = BigDecimal.valueOf(fraction).multiply(BigDecimal.valueOf(y.length))
                .setScale(0, RoundingMode.CEILING).intValueExact();
        target = Math.max(sizes.length, Math.min(y.length - sizes.length, target));
        int[] take = quotas(sizes, target, y.length);
        int[][] groups = groupRows(y, sizes);
        var random = new SplittableRandom(seed);
        int[] test = new int[target], train = new int[y.length - target];
        int t = 0, u = 0;
        for (int c = 0; c < sizes.length; c++) {
            shufflePrefix(groups[c], take[c], random);
            System.arraycopy(groups[c], 0, test, t, take[c]);
            System.arraycopy(groups[c], take[c], train, u, sizes[c] - take[c]);
            t += take[c];
            u += sizes[c] - take[c];
        }
        Arrays.sort(test);
        Arrays.sort(train);
        return List.of(new Split(1, 1, 1, train, test));
    }

    /** Apportion by largest remaining deficit, with label order breaking ties. */
    private static int[] quotas(int[] sizes, int target, int total) {
        int[] take = new int[sizes.length];
        int left = target;
        for (int c = 0; c < sizes.length; c++) {
            int floor = (int) ((long) target * sizes[c] / total);
            take[c] = Math.max(1, Math.min(sizes[c] - 1, floor));
            left -= take[c];
        }
        int direction = Integer.signum(left);
        while (left != 0) {
            int best = -1;
            long score = Long.MIN_VALUE;
            for (int c = 0; c < sizes.length; c++) {
                if (take[c] + direction < 1 || take[c] + direction >= sizes[c]) continue;
                long delta = direction * ((long) target * sizes[c] - (long) total * take[c]);
                if (delta > score) {
                    best = c;
                    score = delta;
                }
            }
            take[best] += direction;
            left -= direction;
        }
        return take;
    }

    private static int[] counts(int[] y) throws IOException {
        if (y == null || y.length < 4 || y.length > MAX_INDICES)
            throw new IOException("Supply between 4 and 50000000 labeled rows");
        int[] sizes = new int[32];
        int k = 0;
        for (int c : y) {
            if (c < 0 || c >= sizes.length)
                throw new IOException("Supply contiguous class indices starting at zero for at most 32 classes");
            sizes[c]++;
            k = Math.max(k, c + 1);
        }
        if (k < 2) throw new IOException("Supply at least two distinct classes");
        for (int c = 0; c < k; c++) {
            if (sizes[c] < 2)
                throw new IOException("Supply at least two rows per class with contiguous indices starting at zero");
        }
        return Arrays.copyOf(sizes, k);
    }

    private static int[][] groupRows(int[] y, int[] sizes) {
        int[][] groups = new int[sizes.length][];
        for (int c = 0; c < sizes.length; c++) groups[c] = new int[sizes[c]];
        int[] next = new int[sizes.length];
        for (int i = 0; i < y.length; i++) groups[y[i]][next[y[i]]++] = i;
        return groups;
    }

    /** Partial Fisher-Yates draw. Unselected positions stay in the suffix. */
    private static void shufflePrefix(int[] rows, int count, SplittableRandom random) {
        for (int i = 0; i < count; i++) {
            int j = random.nextInt(i, rows.length);
            int row = rows[i];
            rows[i] = rows[j];
            rows[j] = row;
        }
    }
}
