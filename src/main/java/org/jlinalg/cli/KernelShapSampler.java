/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.jlinalg.mrpresso.MrPressoRandom;

/** Coalition-size sampling and paired masks for the 0.9.1 R implementation. */
final class KernelShapSampler {
    private final MrPressoRandom rng;

    KernelShapSampler(int seed) {
        rng = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
    }

    boolean[][] draw(int p, int m, int degree) {
        int half = m / 2;
        int[] sizes = sizes(p, half, degree);
        // sample_Z orders the positions in each column by keys from one full R permutation.
        int count = Math.multiplyExact(half, p);
        int[] keys = new int[count];
        int[] remaining = new int[count];
        for (int i = 0; i < count; i++) remaining[i] = i;
        for (int i = 0; i < count; i++) {
            int pick = rng.sampleIndex(count - i);
            keys[i] = remaining[pick];
            remaining[pick] = remaining[count - i - 1];
        }
        boolean[][] rows = new boolean[m][p];
        long[] order = new long[p];
        for (int i = 0; i < half; i++) {
            for (int j = 0; j < p; j++) order[j] = ((long) keys[i * p + j] << 32) | j;
            Arrays.sort(order);
            for (int j = 0; j < p; j++) {
                rows[i][j] = (int) order[j] >= p - sizes[i];
                rows[i + half][j] = !rows[i][j];
            }
        }
        return rows;
    }

    private int[] sizes(int p, int count, int degree) {
        int first = degree + 1;
        int n = p - 2 * degree - 1;
        double[] w = new double[n];
        double sum = 0;
        for (int j = 0; j < n; j++) {
            int k = first + j;
            w[j] = 1 / ((double) k * (p - k));
            sum += w[j];
        }
        int heavy = 0;
        for (int j = 0; j < n; j++) {
            w[j] /= sum;
            if (w[j] * n > .1) heavy++;
        }
        return heavy > 200 ? alias(w, first, count) : cumulative(w, first, count);
    }

    // R's descending heapsort has a specific tie ordering for complementary sizes.
    private int[] cumulative(double[] w, int first, int count) {
        int n = w.length;
        int[] order = new int[n];
        for (int i = 0; i < n; i++) order[i] = i;
        for (int i = n / 2 - 1; i >= 0; i--) sift(order, w, i, n);
        for (int end = n - 1; end > 0; end--) {
            int index = order[end];
            order[end] = order[0];
            order[0] = index;
            sift(order, w, 0, end);
        }
        double[] cumulative = new double[n];
        for (int i = 0; i < n; i++)
            cumulative[i] = w[order[i]] + (i == 0 ? 0 : cumulative[i - 1]);
        int[] result = new int[count];
        for (int i = 0; i < count; i++) {
            double draw = rng.uniform();
            int pos = 0;
            while (pos < n - 1 && draw > cumulative[pos]) pos++;
            result[i] = first + order[pos];
        }
        return result;
    }

    private static void sift(int[] order, double[] w, int index, int end) {
        int item = order[index];
        for (int child = 2 * index + 1; child < end; child = 2 * index + 1) {
            if (child + 1 < end && w[order[child]] > w[order[child + 1]]) child++;
            if (w[item] <= w[order[child]]) break;
            order[index] = order[child];
            index = child;
        }
        order[index] = item;
    }

    private int[] alias(double[] w, int first, int count) {
        int n = w.length;
        int[] bins = new int[n];
        int[] other = new int[n];
        int small = 0;
        int large = n;
        for (int i = 0; i < n; i++) {
            w[i] *= n;
            if (w[i] < 1) bins[small++] = i;
            else bins[--large] = i;
            other[i] = i;
        }
        for (int i = 0; i < n - 1 && small > 0 && large < n; i++) {
            int low = bins[i];
            int high = bins[large];
            other[low] = high;
            w[high] += w[low] - 1;
            if (w[high] < 1) large++;
        }
        int[] result = new int[count];
        for (int i = 0; i < count; i++) {
            int bin = rng.sampleIndex(n);
            result[i] = first + (rng.uniform() < w[bin] ? bin : other[bin]);
        }
        return result;
    }
}
