/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import java.util.Map;
import java.util.SplittableRandom;
import java.util.TreeMap;
import jdistlib.HyperGeometric;

/** Finite-population discovery counts. A row contains distinct gene indexes for one person. */
final class HomLofSampling {
    private HomLofSampling() {}

    static int[] grid(int n, int step) {
        if (n < 1 || step < 1) throw new IllegalArgumentException("Use a positive population and step");
        long length = 2L + (n - 1) / step;
        if (length > 1_000_001) throw new IllegalArgumentException("Increase --step to use at most 1,000,001 sizes");
        int[] sizes = new int[(int) length];
        for (int i = 1; i < sizes.length - 1; i++) sizes[i] = i * step;
        sizes[sizes.length - 1] = n;
        return sizes;
    }

    static Map<Integer,Integer> histogram(int[] counts) {
        var histogram = new TreeMap<Integer,Integer>();
        for (int c : counts) if (c > 0) histogram.merge(c, 1, Integer::sum);
        return histogram;
    }

    // Linearity of expectation holds even for genes carried by the very same people.
    static double expected(int n, int draw, int threshold, Map<Integer,Integer> histogram) {
        if (draw < 0 || draw > n || threshold < 1) throw new IllegalArgumentException("Invalid sample size or threshold");
        if (draw < threshold) return 0;
        double sum = 0, correction = 0;
        for (var entry : histogram.entrySet()) {
            int c = entry.getKey();
            if (c < threshold) continue;
            double prob = tail(n, c, draw, threshold);
            if (!(prob >= 0 && prob <= 1)) throw new ArithmeticException("Non-finite or invalid hypergeometric tail");
            double term = prob * entry.getValue() - correction;
            double next = sum + term;
            correction = (next - sum) - term;
            sum = next;
        }
        return sum;
    }

    private static double tail(int n, int carriers, int draw, int k) {
        if (draw - (n - carriers) >= k) return 1;
        int max = Math.min(carriers, draw);
        if (max == k) {
            double p = 1;
            for (int i = 0; i < k; i++) p *= (double) (Math.max(carriers, draw) - i) / (n - i);
            return p;
        }
        // Below the threshold the upper tail can be tiny. Sum it directly from its first term.
        if ((long) carriers * draw <= (long) n * k) {
            double term = HyperGeometric.density(k, carriers, n - carriers, draw, false);
            double total = term;
            for (int j = k; j < max; j++) {
                term *= ((double) (carriers - j) / (j + 1)) * ((double) (draw - j) / (n - carriers - draw + j + 1));
                if (total + term == total) break;
                total += term;
            }
            return total;
        }
        return HyperGeometric.cumulative(k - 1.0, carriers, n - carriers, draw, false, false);
    }

    static final class Moment {
        private int n;
        private double mean, m2;
        void add(int value) {
            double delta = value - mean;
            mean += delta / ++n;
            m2 += delta * (value - mean);
        }
        int size() { return n; }
        double mean() { return mean; }
        double sd() { return Math.sqrt(m2 / (n - 1)); }
    }

    /** Every prefix of a uniform permutation is a uniform sample without replacement.
     * Reusing prefixes couples sizes within a draw. Replicates use fresh random swaps. */
    static Moment[][] simulate(int[][] rows, int genes, int[] sizes, int[] thresholds,
                               int replicates, SplittableRandom random) {
        if (replicates < 2) throw new IllegalArgumentException("At least two replicates are required to estimate SD");
        var moments = new Moment[sizes.length][thresholds.length];
        for (int i = 0; i < sizes.length; i++) {
            if (sizes[i] < 0 || sizes[i] > rows.length || i > 0 && sizes[i] <= sizes[i - 1])
                throw new IllegalArgumentException("Expected increasing sample sizes within the reference pool");
            Arrays.setAll(moments[i], k -> new Moment());
        }
        int[] order = new int[rows.length], counts = new int[genes], found = new int[thresholds.length];
        Arrays.setAll(order, i -> i);
        for (int rep = 0; rep < replicates; rep++) {
            Arrays.fill(counts, 0);
            Arrays.fill(found, 0);
            int i = 0;
            for (int j = 0; j < sizes.length; j++) {
                while (i < sizes[j]) {
                    int swap = i + random.nextInt(rows.length - i);
                    int person = order[swap];
                    order[swap] = order[i];
                    order[i++] = person;
                    for (int gene : rows[person]) {
                        int c = ++counts[gene];
                        for (int t = 0; t < thresholds.length; t++)
                            if (c == thresholds[t]) found[t]++;
                    }
                }
                for (int t = 0; t < thresholds.length; t++) moments[j][t].add(found[t]);
            }
        }
        return moments;
    }
}
