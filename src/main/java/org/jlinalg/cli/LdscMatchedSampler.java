/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.util.Arrays;
import java.util.Random;

/** Joint MAF and absolute TSS-distance matching for the P183 random SNP comparison. */
final class LdscMatchedSampler {
    private static final long MAX_CELLS = 50_000_000L;

    private LdscMatchedSampler() {}

    /** Interior cuts define half-open bins. The final bin includes MAF 0.5. */
    static int bin(double[] cuts, double value) {
        int found = Arrays.binarySearch(cuts, value);
        return found >= 0 ? found + 1 : ~found;
    }

    static int bin(long[] cuts, long value) {
        int found = Arrays.binarySearch(cuts, value);
        return found >= 0 ? found + 1 : ~found;
    }

    private static long key(double[] mafCuts, long[] distanceCuts, double maf, long distance) {
        return ((long) bin(mafCuts, maf) << 32) | bin(distanceCuts, distance);
    }

    /**
     * Returns zero-based panel indices, with one row per repeat and columns in target input order.
     * Each repeat draws without replacement. Controls can recur across repeats.
     */
    static int[][] draw(double[] maf, long[] distance, boolean[] target, boolean[] pool,
                        double[] mafCuts, long[] distanceCuts, int repeats, long seed) throws IOException {
        if (maf == null || distance == null || target == null || pool == null
                || maf.length != distance.length || maf.length != target.length || maf.length != pool.length)
            throw new IOException("Supply aligned MAF, absolute TSS distance, target and control pool arrays");
        if (repeats < 1 || repeats > 10_000)
            throw new IOException("Require 1 to 10000 matched control repeats");
        if (mafCuts == null || distanceCuts == null)
            throw new IOException("Declare both MAF and TSS-distance cuts");
        double lastMaf = 0;
        for (double cut : mafCuts) {
            if (!(cut > lastMaf && cut < 0.5))
                throw new IOException("MAF cuts must be strictly increasing inside (0, 0.5)");
            lastMaf = cut;
        }
        long lastDistance = 0;
        for (long cut : distanceCuts) {
            if (cut <= lastDistance)
                throw new IOException("Absolute TSS-distance cuts must be positive and strictly increasing");
            lastDistance = cut;
        }
        int targets = 0, candidates = 0;
        for (int i = 0; i < maf.length; i++) {
            if (!(maf[i] > 0 && maf[i] <= 0.5) || distance[i] < 0)
                throw new IOException("Require MAF in (0, 0.5] and nonnegative TSS distance at panel row " + (i + 1));
            if (target[i] && pool[i])
                throw new IOException("Target and control pool overlap at panel row " + (i + 1));
            if (target[i]) targets++;
            if (pool[i]) candidates++;
        }
        if (targets == 0 || candidates == 0)
            throw new IOException("Supply at least one target and one eligible control SNP");
        if ((long) repeats * targets > MAX_CELLS)
            throw new IOException("Matched control draws exceed " + MAX_CELLS + " cells. Reduce repeats or targets.");

        // Index only occupied target strata. Never allocate the Cartesian product of the cuts.
        long[] keys = new long[targets];
        int count = 0;
        for (int i = 0; i < maf.length; i++)
            if (target[i]) keys[count++] = key(mafCuts, distanceCuts, maf[i], distance[i]);
        Arrays.sort(keys);
        int groups = 0;
        for (long k : keys)
            if (groups == 0 || keys[groups - 1] != k) keys[groups++] = k;

        int[] strata = new int[targets];
        int[] cursor = new int[groups];
        int[] start = new int[groups + 1];
        count = 0;
        for (int i = 0; i < maf.length; i++) {
            if (!target[i] && !pool[i]) continue;
            int b = Arrays.binarySearch(keys, 0, groups, key(mafCuts, distanceCuts, maf[i], distance[i]));
            if (target[i]) {
                strata[count++] = b;
                cursor[b]++;
            } else if (b >= 0) {
                start[b + 1]++;
            }
        }
        for (int b = 0; b < groups; b++) {
            if (start[b + 1] < cursor[b])
                throw new IOException("Insufficient matched SNPs in zero-based MAF bin " + (keys[b] >>> 32)
                        + ", TSS-distance bin " + (int) keys[b] + ". Need " + cursor[b] + ", available "
                        + start[b + 1] + ". Review the pool and declared cuts.");
            start[b + 1] += start[b];
        }
        // A single flat pool stores each stratum's eligible indices in original panel order.
        int[] controls = new int[start[groups]];
        System.arraycopy(start, 0, cursor, 0, groups);
        for (int i = 0; i < maf.length; i++) {
            if (!pool[i]) continue;
            int b = Arrays.binarySearch(keys, 0, groups, key(mafCuts, distanceCuts, maf[i], distance[i]));
            if (b >= 0) controls[cursor[b]++] = i;
        }
        System.arraycopy(start, 0, cursor, 0, groups);

        // Partial Fisher-Yates. Reverse the swaps to replay each draw from the same input order
        // in O(targets) time per repeat, even when the eligible pool is much larger.
        int[][] draws = new int[repeats][targets];
        int[] swaps = new int[targets];
        Random random = new Random(seed);
        for (int[] draw : draws) {
            for (int t = 0; t < targets; t++) {
                int b = strata[t], first = cursor[b]++;
                swaps[t] = first + random.nextInt(start[b + 1] - first);
                swap(controls, first, swaps[t]);
                draw[t] = controls[first];
            }
            for (int t = targets - 1; t >= 0; t--)
                swap(controls, --cursor[strata[t]], swaps[t]);
        }
        return draws;
    }

    private static void swap(int[] a, int i, int j) {
        int value = a[i];
        a[i] = a[j];
        a[j] = value;
    }
}
