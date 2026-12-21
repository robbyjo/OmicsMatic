/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.BitSet;
import java.util.concurrent.CancellationException;
import org.jlinalg.mrpresso.MrPressoRandom;
import org.jlinalg.settest.RSourceColumnSum;

/**
 * Simulation branch of limma 3.46 geneSetTest with R's MT/Rejection sampling.
 * Use one instance per seeded analysis, in the original order of gene sets.
 * Inputs to test already have the statistic transformation for the requested
 * alternative. For "either", take absolute values only after averaging.
 */
final class LimmaSampling {
    private final MrPressoRandom random;

    LimmaSampling(int seed) {
        random = new MrPressoRandom(seed, MrPressoRandom.Sampling.REJECTION);
    }

    double test(double[] transformed, int[] selected, boolean either, int nsim) {
        if (nsim < 1 || transformed == null || transformed.length == 0 || selected == null
                || selected.length > transformed.length)
            throw new IllegalArgumentException("Supply finite statistics, valid member indices and positive nsim.");
        for (double value : transformed) {
            if (!Double.isFinite(value))
                throw new IllegalArgumentException("Supply finite statistics for the entire gene universe.");
        }
        int n = transformed.length, m = selected.length;
        if (m == 0) return 1; // limma returns before sampling.
        if (n == 1 && transformed[0] >= 1)
            throw new IllegalArgumentException("R sample(x, 1) treats a single score >= 1 as a population size. Supply a larger universe.");
        BitSet used = new BitSet(n);
        for (int index : selected) {
            if (index < 0 || index >= n || used.get(index))
                throw new IllegalArgumentException("Use distinct zero-based indices within the supplied universe.");
            used.set(index);
        }
        used.clear();
        double observed = mean(transformed, selected);
        if (either) observed = Math.abs(observed);
        boolean hash = n > 10_000_000 && m <= n / 2;
        // Reuse workspaces across replicates. Even a full set or a constant panel
        // consumes sample.int draws, including the last draw from a singleton.
        int[] pool = hash || m == 1 ? null : new int[n];
        if (pool != null) for (int i = 0; i < n; i++) pool[i] = i;
        int[] draw = new int[m], changed = pool == null ? null : new int[m];
        long tail = 1;
        for (int sim = 0; sim < nsim; sim++) {
            if (Thread.currentThread().isInterrupted())
                throw new CancellationException("Gene-set sampling interrupted");
            if (m == 1) draw[0] = random.sampleIndex(n);
            else if (hash) drawSparse(n, draw, used);
            else drawDense(pool, draw, changed);
            double sampled = mean(transformed, draw);
            if ((either ? Math.abs(sampled) : sampled) >= observed) tail++;
        }
        return tail / (nsim + 1.0);
    }

    // R sample.int's shrinking pool. Restore changed slots backwards without
    // allocating or copying the entire universe on every replicate.
    private void drawDense(int[] pool, int[] draw, int[] changed) {
        for (int i = 0; i < draw.length; i++) {
            int remaining = pool.length - i;
            int pick = random.sampleIndex(remaining);
            draw[i] = pool[pick];
            changed[i] = pick;
            pool[pick] = pool[remaining - 1];
        }
        for (int i = draw.length - 1; i >= 0; i--) pool[changed[i]] = draw[i];
    }

    // R's large-population sample2 branch draws from the whole universe and
    // rejects repeated indices. Clear only the sampled bits between replicates.
    private void drawSparse(int n, int[] draw, BitSet used) {
        for (int i = 0; i < draw.length; i++) {
            int pick = random.sampleIndex(n);
            while (used.get(pick)) pick = random.sampleIndex(n);
            used.set(pick);
            draw[i] = pick;
        }
        for (int index : draw) used.clear(index);
    }

    /**
     * Compensate summation and division before the inclusive comparison. R's
     * platform-specific long-double mean may round differently for severe
     * cancellation, subnormals or nearly tied means. No comparison tolerance
     * is added. An extended accumulator handles overflow of a finite sum.
     */
    private static double mean(double[] values, int[] indices) {
        double sum = 0, correction = 0;
        for (int index : indices) {
            double x = values[index], next = sum + x;
            if (!Double.isFinite(next)) {
                var extended = new RSourceColumnSum();
                for (int i : indices) extended.add(values[i]);
                return extended.mean(indices.length);
            }
            correction += Math.abs(sum) >= Math.abs(x) ? (sum - next) + x : (x - next) + sum;
            sum = next;
        }
        double average = sum / indices.length;
        return average + (Math.fma(-average, indices.length, sum) + correction) / indices.length;
    }
}
