/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.util.ArrayDeque;
import java.util.ArrayList;
import java.util.List;
import org.jlinalg.omics.CellexStatistics;
import org.jlinalg.stats.NumpyRandomState;

/** OncodriveFML 2.4.0 arithmetic-mean null sampling for supplied numeric score distributions. */
final class OncodriveFmlSampler {
    private OncodriveFmlSampler() {}

    static record Input(String id, long seed, double[] observed, double[] scores, double[] probabilities) {}
    static record Result(long samples, long positive, long negative) {}

    /**
     * Jobs arrive in result order. The master has already issued all element seeds.
     * Only unfinished jobs need to keep a score distribution between sampling rounds.
     */
    static List<Result> run(Iterable<Input> jobs, NumpyRandomState master, int sampling,
                            int maximum, int minimumHits, int chunkMillions) throws IOException {
        if (sampling < 1 || maximum < sampling || minimumHits < 0 || chunkMillions < 1)
            throw new IOException("Check initial sampling, maximum, minimum hit count and chunk size");
        long budget = chunkMillions * 1_000_000L;
        var results = new ArrayList<Result>();
        var active = new ArrayDeque<Walker>();
        try {
            for (Input job : jobs) {
                validate(job);
                int width = job.observed().length;
                double target = mean(job.observed());
                int block = blockSize(sampling, width, budget);
                Result current = first(job, target, block);
                if (block < sampling || (sampling < maximum && current.positive() < minimumHits)) {
                    Walker walker = new Walker(results.size(), job, target);
                    // Use the original block size for all initial partitions including the remainder.
                    current = walker.extend(current, sampling, block, master);
                    if (sampling < maximum && current.positive() < minimumHits) active.addLast(walker);
                }
                results.add(current);
            }
        } catch (UncheckedIOException e) {
            throw e.getCause();
        }
        // Breadth-first: give every eligible element its next batch before extending any again.
        while (!active.isEmpty()) {
            Walker walker = active.removeFirst();
            Result prior = results.get(walker.index);
            int target = (int) Math.min(maximum, prior.samples() * 10);
            int block = blockSize(target - (int) prior.samples(), walker.width, budget);
            Result updated = walker.extend(prior, target, block, master);
            results.set(walker.index, updated);
            if (target < maximum && updated.positive() < minimumHits) active.addLast(walker);
        }
        return List.copyOf(results);
    }

    private static void validate(Input job) throws IOException {
        if (job == null || job.id() == null || job.id().isBlank())
            throw new IOException("A sampling element must have an ID");
        if (job.seed() < 0 || job.seed() > 0xffffffffL || job.observed() == null || job.observed().length == 0
                || job.scores() == null || job.scores().length == 0 || job.probabilities() == null
                || job.scores().length != job.probabilities().length)
            throw new IOException("Check seed and observed, score and probability dimensions for " + job.id());
        for (double value : job.observed())
            if (!Double.isFinite(value)) throw new IOException("Nonfinite observation for " + job.id());
        for (double value : job.scores())
            if (!Double.isFinite(value)) throw new IOException("Nonfinite score for " + job.id());
    }

    private static int blockSize(int samples, int width, long budget) throws IOException {
        long chunks = (long) samples * width / budget;
        int size = (int) (samples / Math.max(1L, chunks));
        if (size == 0) throw new IOException("Sampling partition has zero rows. Increase the chunk size.");
        return size;
    }

    private static double mean(double[] row) throws IOException {
        double value = CellexStatistics.numpySum(row, false) / row.length;
        if (!Double.isFinite(value)) throw new IOException("Nonfinite arithmetic mean. Check score magnitudes.");
        return value;
    }

    /** Legacy NumPy choice uses a compensated validation sum but an ordinary cumulative distribution. */
    private static Result first(Input job, double target, int count) throws IOException {
        double[] cdf = new double[job.scores().length];
        double sum = 0, corrected = 0, error = 0;
        for (int i = 0; i < cdf.length; i++) {
            double p = job.probabilities()[i];
            if (p < 0 || !Double.isFinite(p))
                throw new IOException("Nonfinite or negative probability for " + job.id());
            double term = p - error, next = corrected + term;
            error = (next - corrected) - term;
            corrected = next;
            sum += p;
            cdf[i] = sum;
        }
        if (!Double.isFinite(corrected) || Math.abs(corrected - 1) > 0x1.0p-26)
            throw new IOException("Probabilities must sum to one for " + job.id());
        for (int i = 0; i < cdf.length; i++) cdf[i] /= sum;
        var random = new NumpyRandomState(job.seed());
        double[] row = new double[job.observed().length];
        long positive = 0, negative = 0;
        for (int k = 0; k < count; k++) {
            for (int i = 0; i < row.length; i++) {
                double draw = random.uniform();
                int lo = 0, hi = cdf.length;
                while (lo < hi) {
                    int mid = (lo + hi) >>> 1;
                    if (cdf[mid] <= draw) lo = mid + 1;
                    else hi = mid;
                }
                row[i] = job.scores()[lo];
            }
            double value = mean(row);
            if (value >= target) positive++;
            if (value <= target) negative++;
        }
        return new Result(count, positive, negative);
    }

    /** The two randint upper bounds are exclusive. Rejection consumes a fresh MT word. */
    private static long seed(NumpyRandomState state, long mask) {
        long value;
        do value = state.nextInt() & mask; while (value == mask);
        return value;
    }

    private static final class Walker {
        final int index, width;
        final double target;
        final double[] scores, cutoff;
        final int[] alias;

        Walker(int index, Input job, double target) {
            this.index = index;
            this.width = job.observed().length;
            this.target = target;
            scores = job.scores();
            int n = scores.length;
            cutoff = new double[n];
            alias = new int[n];
            int[] smaller = new int[n], larger = new int[n];
            int low = 0, high = 0;
            for (int i = 0; i < n; i++) {
                // The reference uses index -1 for an unassigned alias (last score).
                alias[i] = n - 1;
                cutoff[i] = job.probabilities()[i] * n;
                if (cutoff[i] < 1) smaller[low++] = i;
                else if (cutoff[i] > 1) larger[high++] = i;
            }
            while (low > 0 && high > 0) {
                int i = smaller[--low], donor = larger[high - 1];
                alias[i] = donor;
                cutoff[donor] -= 1 - cutoff[i];
                if (cutoff[donor] < 1) {
                    smaller[low++] = donor;
                    high--;
                }
            }
        }

        Result extend(Result prior, int total, int block, NumpyRandomState master) throws IOException {
            long positive = prior.positive(), negative = prior.negative();
            int left = total - (int) prior.samples();
            while (left > 0) {
                int size = Math.min(left, block);
                left -= size;
                var local = new NumpyRandomState(seed(master, 0xffffffffL));
                while (size > 0) {
                    int count = Math.min(size, 2_000_000_000);
                    size -= count;
                    // POSIX srand48 initializes a separate 48-bit stream for each subpartition.
                    long state = (seed(local, 0x7fffffffL) << 16) | 0x330eL;
                    for (int k = 0; k < count; k++) {
                        double sum = 0;
                        for (int i = 0; i < width; i++) {
                            state = next48(state);
                            double coin = state * 0x1.0p-48;
                            state = next48(state);
                            int slot = (int) (state * 0x1.0p-48 * scores.length);
                            sum += scores[coin <= cutoff[slot] ? slot : alias[slot]];
                        }
                        // Walker accumulates in draw order, unlike the pairwise NumPy first partition.
                        double value = sum / width;
                        if (!Double.isFinite(value)) throw new IOException("Nonfinite Walker mean. Check score magnitudes.");
                        if (value >= target) positive++;
                        if (value <= target) negative++;
                    }
                }
            }
            return new Result(total, positive, negative);
        }

        private static long next48(long value) {
            return (value * 0x5deece66dL + 11) & 0xffffffffffffL;
        }
    }
}
