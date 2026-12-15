/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;

/** LISI from the directed distance graph supplied to scib-metrics 0.3.3. */
final class ScibMetricsNativeLisi {
    private ScibMetricsNativeLisi() {}

    record Result(double clisi, double ilisi, double[] perCellLabel, double[] perCellBatch,
                  int usedNeighbors, double effectivePerplexity) {}

    static Result compute(int[] offsets, int[] indices, double[] distances, String[] labels,
                          String[] batches, Double perplexity, boolean scale) {
        int n = labels.length;
        if (n == 0 || batches.length != n || offsets.length != n + 1 || offsets[0] != 0
                || offsets[n] != indices.length || indices.length != distances.length)
            throw new IllegalArgumentException("Invalid kNN graph or categorical dimensions");
        int k = -1, widest = 0;
        for (int i = 0; i < n; i++) {
            int start = offsets[i], end = offsets[i + 1];
            if (end < start || end > indices.length) throw new IllegalArgumentException("Invalid kNN row offsets");
            widest = Math.max(widest, end - start);
            int positives = 0;
            for (int e = start; e < end; e++) {
                if (indices[e] < 0 || indices[e] >= n || distances[e] < 0 || !Double.isFinite(distances[e]))
                    throw new IllegalArgumentException("Expected an in-range cell index and finite nonnegative distance");
                if (distances[e] != 0) positives++;
            }
            // convert_knn_graph_to_idx counts X.nonzero() and therefore skips rows with zero positive entries.
            if (positives == 0) continue;
            if (k != -1 && positives != k)
                throw new IllegalArgumentException("Each nonempty row must have the same number of nonzero distances");
            k = positives;
        }
        if (k <= 0) throw new IllegalArgumentException("The kNN graph contains no positive distances");
        double target = perplexity == null ? k / 3 : perplexity;
        if (target < 0 || !Double.isFinite(target)) throw new IllegalArgumentException("Perplexity must be finite and nonnegative");
        var types = ScibMetricsNative.Categories.encode(labels);
        var donors = ScibMetricsNative.Categories.encode(batches);
        int[] order = new int[widest], temp = new int[widest];
        float[] d = new float[k], weights = new float[k];
        float[] cellMass = new float[types.sizes().length], batchMass = new float[donors.sizes().length];
        double[] cellLisi = new double[n], batchLisi = new double[n];
        float logTarget = (float) Math.log((float) target);
        for (int i = 0; i < n; i++) {
            int size = offsets[i + 1] - offsets[i];
            if (size < k) throw new IllegalArgumentException("A sparse row has fewer stored distances than k");
            for (int j = 0; j < size; j++) order[j] = offsets[i] + j;
            sortByDistance(order, temp, size, distances);
            for (int j = 0; j < k; j++) d[j] = (float) distances[order[j]];
            float entropy = probabilities(d, weights, logTarget);
            if (entropy == 0) {
                // The source returns Simpson=-1 for this condition; retain its inverse.
                cellLisi[i] = batchLisi[i] = -1;
                continue;
            }
            for (int j = 0; j < k; j++) {
                int to = indices[order[j]];
                cellMass[types.codes()[to]] += weights[j];
                batchMass[donors.codes()[to]] += weights[j];
            }
            cellLisi[i] = inverseSimpson(cellMass, types.codes(), order, indices, k);
            batchLisi[i] = inverseSimpson(batchMass, donors.codes(), order, indices, k);
        }
        double clisi = median(cellLisi), ilisi = median(batchLisi);
        if (scale) {
            clisi = (types.sizes().length - clisi) / (types.sizes().length - 1);
            ilisi = (ilisi - 1) / (donors.sizes().length - 1);
        }
        return new Result(clisi, ilisi, cellLisi, batchLisi, k, target);
    }

    private static double inverseSimpson(float[] mass, int[] codes, int[] order, int[] indices, int k) {
        float dot = 0;
        for (int j = 0; j < k; j++) {
            int code = codes[indices[order[j]]];
            dot += mass[code] * mass[code];
            mass[code] = 0;
        }
        return 1.0f / dot;
    }

    /** Stable merge sorting preserves CSR storage order for equal distances. */
    private static void sortByDistance(int[] order, int[] tmp, int size, double[] distances) {
        for (int width = 1; width < size; width = (int)Math.min((long)size, 2L * width)) {
            for (int from = 0; from < size;) {
                int mid = (int)Math.min((long)size, (long)from + width);
                int end = (int)Math.min((long)size, (long)mid + width);
                int left = from, right = mid;
                for (int write = from; write < end; write++) {
                    if (right == end || left < mid && distances[order[left]] <= distances[order[right]])
                        tmp[write] = order[left++];
                    else tmp[write] = order[right++];
                }
                from = end;
            }
            System.arraycopy(tmp, 0, order, 0, size);
        }
    }

    private static float probabilities(float[] distances, float[] out, float logTarget) {
        float beta = 1, lower = Float.NEGATIVE_INFINITY, upper = Float.POSITIVE_INFINITY;
        float entropy = entropy(distances, beta, out);
        for (int tries = 0; tries < 50 && Math.abs(entropy - logTarget) > 1e-5f; tries++) {
            if (entropy > logTarget) {
                lower = beta;
                beta = Float.isInfinite(upper) ? beta * 2 : (beta + upper) / 2;
            } else {
                upper = beta;
                beta = Float.isInfinite(lower) ? beta / 2 : (beta + lower) / 2;
            }
            entropy = entropy(distances, beta, out);
        }
        return entropy;
    }

    private static float entropy(float[] distances, float beta, float[] probability) {
        float total = 0, weightedDistance = 0;
        for (int j = 0; j < distances.length; j++) {
            float p = (float)Math.exp(-distances[j] * beta);
            // The CPU XLA float32 exponential flushes subnormal results to zero.
            // Keeping gradual underflow can change the entropy search and selected weights.
            if (p < Float.MIN_NORMAL) p = 0;
            probability[j] = p;
            total += p;
            float term = distances[j] * p;
            if (!Float.isNaN(term)) weightedDistance += term;
        }
        if (total == 0) return 0;
        for (int j = 0; j < probability.length; j++) probability[j] /= total;
        return (float)Math.log(total) + beta * weightedDistance / total;
    }

    private static double median(double[] source) {
        double[] sorted = source.clone();
        Arrays.sort(sorted);
        int n = sorted.length;
        while (n > 0 && Double.isNaN(sorted[n - 1])) n--;
        if (n == 0) return Double.NaN;
        if ((n & 1) != 0) return sorted[n / 2];
        return ((float)sorted[n / 2 - 1] + (float)sorted[n / 2]) / 2.0f;
    }
}
