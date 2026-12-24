/* SPDX-License-Identifier: GPL-3.0-or-later
 * Harmony iteration adapted from harmonypy 0.0.10, harmony.py
 * Copyright (C) 2018 Ilya Korsunsky, 2019 Kamil Slowikowski
 */
package org.jlinalg.cli;

import java.util.Arrays;
import org.jlinalg.stats.NumpyRandomState;

/** Soft clustering and correction for the harmonypy 0.0.10 scalar-sigma profile. */
final class HarmonyFit {
    private static final int BLOCKS = 20, CLUSTER_STEPS = 20;
    private static final double CLUSTER_EPSILON = 1e-5, HARMONY_EPSILON = 1e-4;

    /** Both matrices are cell-major. Rounds are the zero-based last step of each clustering pass. */
    record Result(double[][] corrected, double[][] memberships, double[] objective,
                  int[] rounds, boolean converged) {}

    private final int n, k, levels;
    private final int[][] categories;
    private final double[] theta, proportions;
    private final double sigma;
    private final NumpyRandomState random;
    private final double[][] unit, r, centers;
    private final double[][] observed, expected, blockCounts, factors;
    private final double[] blockMass, distances;
    private final int[] order;

    static Result fit(double[][] x, int[][] categories, double[] theta, double[] lambda,
                      int clusters, int seed, int iterations, double sigma) {
        if (iterations < 1 || clusters < 2 || clusters > x.length || !(sigma > 0 && Double.isFinite(sigma)))
            throw new IllegalArgumentException("Check Harmony iterations, cluster count and positive sigma");
        if (categories.length != x.length || theta.length == 0 || theta.length != lambda.length)
            throw new IllegalArgumentException("Match Harmony metadata and per-level penalties to the input");
        for (int j = 0; j < theta.length; j++) {
            if (!(Double.isFinite(theta[j]) && theta[j] >= 0 && Double.isFinite(lambda[j]) && lambda[j] > 0))
                throw new IllegalArgumentException("Use finite nonnegative theta and positive lambda");
        }
        return new HarmonyFit(x, categories, theta, clusters, seed, sigma).run(x, lambda, iterations);
    }

    private HarmonyFit(double[][] x, int[][] categories, double[] theta, int k, int seed, double sigma) {
        this.n = x.length;
        this.k = k;
        this.levels = theta.length;
        this.categories = categories;
        this.theta = theta;
        this.sigma = sigma;
        // NumPy shuffles use a separate state from the integer-seeded sklearn initializer.
        random = new NumpyRandomState(seed);
        proportions = new double[levels];
        unit = new double[n][x[0].length];
        order = new int[n];
        for (int i = 0; i < n; i++) {
            if (x[i].length != unit[i].length || categories[i].length == 0 ||
                    categories[i].length != categories[0].length)
                throw new IllegalArgumentException("Inconsistent Harmony dimensions at cell " + (i+1));
            order[i] = i;
            for (int level : categories[i]) {
                if (level < 0 || level >= levels) throw new IllegalArgumentException("Unknown Harmony category");
                proportions[level]++;
            }
            // Initial scaling by the signed maximum also reverses all-negative input rows.
            double max = Double.NEGATIVE_INFINITY;
            for (double value : x[i]) max = Math.max(max, value);
            if (max == 0 || !Double.isFinite(max))
                throw new IllegalArgumentException("Harmony requires a finite nonzero maximum at cell " + (i+1));
            for (int j = 0; j < x[i].length; j++) unit[i][j] = x[i][j] / max;
            normalize(unit[i], "initial cell", i);
        }
        for (int j = 0; j < levels; j++) proportions[j] /= n;
        centers = HarmonyKmeans.fit(unit, k, seed);
        for (int c = 0; c < k; c++) normalize(centers[c], "initial centroid", c);
        r = new double[n][k];
        observed = new double[k][levels];
        expected = new double[k][levels];
        blockCounts = new double[k][levels];
        blockMass = new double[k];
        factors = new double[k][levels];
        distances = new double[k];
    }

    private Result run(double[][] x, double[] lambda, int iterations) {
        double[] history = new double[iterations + 1];
        int[] rounds = new int[iterations];
        double[] inner = new double[CLUSTER_STEPS];
        history[0] = assign(true);
        for (int t = 0; t < iterations; t++) {
            for (int step = 0; step < CLUSTER_STEPS; step++) {
                recenter();
                inner[step] = assign(false);
                rounds[t] = step;
                // Two overlapping three-step sums, first checked after the fifth assignment.
                if (step > 3) {
                    double last = inner[step-1] + inner[step-2] + inner[step-3];
                    double now = inner[step] + inner[step-1] + inner[step-2];
                    if (Math.abs(last - now) / Math.abs(last) < CLUSTER_EPSILON) break;
                }
            }
            history[t+1] = inner[rounds[t]];
            double[][] corrected = HarmonyRidge.correct(x, r, categories, lambda);
            for (int i = 0; i < n; i++) {
                System.arraycopy(corrected[i], 0, unit[i], 0, unit[i].length);
                normalize(unit[i], "corrected cell", i);
            }
            // The upstream outer criterion is signed. An objective increase also stops the fit.
            boolean converged = (history[t] - history[t+1]) / Math.abs(history[t]) < HARMONY_EPSILON;
            if (converged || t+1 == iterations)
                return new Result(corrected, r, Arrays.copyOf(history, t+2), Arrays.copyOf(rounds, t+1), converged);
        }
        throw new AssertionError("Missing Harmony iteration");
    }

    private static void normalize(double[] row, String kind, int index) {
        double sum = 0;
        for (double v : row) sum += v*v;
        if (!(sum > 0 && Double.isFinite(sum)))
            throw new IllegalArgumentException("Zero or nonfinite Harmony norm for " + kind + " " + (index+1)
                    + ". Check input scale and cluster count");
        double norm = Math.sqrt(sum);
        for (int j = 0; j < row.length; j++) row[j] /= norm;
    }

    private void recenter() {
        for (double[] center : centers) Arrays.fill(center, 0);
        for (int i = 0; i < n; i++) {
            for (int c = 0; c < k; c++) {
                double weight = r[i][c];
                for (int j = 0; j < unit[i].length; j++) centers[c][j] += weight * unit[i][j];
            }
        }
        for (int c = 0; c < k; c++) normalize(centers[c], "centroid", c);
    }

    /** Accumulate a block before changing the global counts. Categorical IDs encode sparse one-hot rows. */
    private void adjustCounts(int from, int to, int sign) {
        Arrays.fill(blockMass, 0);
        for (double[] row : blockCounts) Arrays.fill(row, 0);
        for (int pos = from; pos < to; pos++) {
            int i = order[pos];
            for (int c = 0; c < k; c++) {
                double mass = r[i][c];
                blockMass[c] += mass;
                for (int j : categories[i]) blockCounts[c][j] += mass;
            }
        }
        for (int c = 0; c < k; c++) {
            for (int j = 0; j < levels; j++) {
                observed[c][j] += sign * blockCounts[c][j];
                expected[c][j] += sign * blockMass[c] * proportions[j];
                if (sign < 0)
                    factors[c][j] = Math.pow((expected[c][j]+1) / (observed[c][j]+1), theta[j]);
            }
        }
    }

    private double assign(boolean initial) {
        if (!initial) {
            for (int i = 0; i < n; i++) order[i] = i;
            for (int i = n-1; i > 0; i--) {
                int j = HarmonyPytorchKmeans.numpyIndex(random, i);
                int swap = order[i];
                order[i] = order[j];
                order[j] = swap;
            }
        }
        // Match numpy.array_split. Larger blocks precede the smaller ones.
        int blocks = initial ? 1 : BLOCKS;
        double error = 0, entropy = 0;
        int from = 0;
        for (int b = 0; b < blocks && from < n; b++) {
            int to = from + n / blocks + (b < n % blocks ? 1 : 0);
            if (!initial) adjustCounts(from, to, -1);
            for (int pos = from; pos < to; pos++) {
                int i = order[pos];
                double[] weights = r[i];
                double largest = Double.NEGATIVE_INFINITY;
                for (int c = 0; c < k; c++) {
                    double cosine = 0;
                    for (int j = 0; j < unit[i].length; j++) cosine += centers[c][j] * unit[i][j];
                    distances[c] = 2 * (1 - cosine);
                    weights[c] = -distances[c] / sigma;
                    largest = Math.max(largest, weights[c]);
                }
                double sum = 0;
                for (int c = 0; c < k; c++) {
                    double diversity = initial ? 1 : 0;
                    if (!initial) for (int j : categories[i]) diversity += factors[c][j];
                    weights[c] = Math.exp(weights[c] - largest) * diversity;
                    sum += weights[c];
                }
                if (!(sum > 0 && Double.isFinite(sum)))
                    throw new IllegalArgumentException("Invalid Harmony membership weights at cell " + (i+1)
                            + ". Check theta and sigma");
                for (int c = 0; c < k; c++) {
                    double w = weights[c] /= sum;
                    error += w * distances[c];
                    if (w > 0) entropy += w * Math.log(w) * sigma;
                }
            }
            adjustCounts(from, to, 1);
            from = to;
        }
        // Sum the cross entropy by category using its total observed responsibility.
        double cross = 0;
        for (int c = 0; c < k; c++) {
            for (int j = 0; j < levels; j++) {
                double count = observed[c][j];
                cross += count * sigma * theta[j] * Math.log((count + 1) / (expected[c][j] + 1));
            }
        }
        double objective = error + entropy + cross;
        if (!Double.isFinite(objective))
            throw new IllegalArgumentException("Nonfinite Harmony objective. Review input scale and penalties");
        return objective;
    }
}
