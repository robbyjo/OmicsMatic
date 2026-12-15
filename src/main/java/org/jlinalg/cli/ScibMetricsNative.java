/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** Operation-level scores following the scib-metrics 0.3.3 benchmark. */
final class ScibMetricsNative {
    private ScibMetricsNative() {}

    record Silhouettes(double label, double batch, double isolated, int eligibleBatchLabels, int isolatedLabelCount) {}
    record Agreement(double nmi, double ari) {}

    record Categories(int[] codes, int[] sizes) {
        static Categories encode(String[] names) {
            Map<String, Integer> ids = new HashMap<>();
            int[] codes = new int[names.length];
            for (int i = 0; i < names.length; i++) {
                if (names[i] == null) throw new IllegalArgumentException("A cell is missing its categorical label");
                codes[i] = ids.computeIfAbsent(names[i], unused -> ids.size());
            }
            int[] sizes = new int[ids.size()];
            for (int code : codes) sizes[code]++;
            return new Categories(codes, sizes);
        }
    }

    /** Euclidean silhouettes use a single streamed pass over cell pairs. */
    static Silhouettes silhouettes(double[][] x, String[] labels, String[] batches, Integer isoThreshold, boolean rescale) {
        int n = x.length;
        if (n == 0 || labels.length != n || batches.length != n)
            throw new IllegalArgumentException("Embedding, labels and batches must contain the same nonempty set of cells");
        int dims = x[0].length;
        if (dims == 0) throw new IllegalArgumentException("Supply at least one embedding dimension");
        float[][] coords = new float[n][dims];
        for (int i = 0; i < n; i++) {
            if (x[i].length != dims) throw new IllegalArgumentException("Inconsistent number of embedding dimensions");
            for (int j = 0; j < dims; j++) {
                coords[i][j] = (float) x[i][j];
                if (!Float.isFinite(coords[i][j])) throw new IllegalArgumentException("Embedding exceeds finite float32 range");
            }
        }
        Categories truth = Categories.encode(labels);
        int[] cellLabel = truth.codes(), sizes = truth.sizes();
        int labelCount = sizes.length;
        List<Map<String, Integer>> nested = new ArrayList<>(labelCount);
        for (int l = 0; l < labelCount; l++) nested.add(new HashMap<>());
        int[] cellBatch = new int[n];
        for (int i = 0; i < n; i++) {
            if (batches[i] == null) throw new IllegalArgumentException("A cell is missing its batch");
            Map<String, Integer> map = nested.get(cellLabel[i]);
            cellBatch[i] = map.computeIfAbsent(batches[i], unused -> map.size());
        }
        int[][] batchSizes = new int[labelCount][];
        boolean[] eligible = new boolean[labelCount];
        int minBatches = Integer.MAX_VALUE, eligibleCount = 0, maxBatches = 0;
        for (int l = 0; l < labelCount; l++) {
            int width = nested.get(l).size();
            minBatches = Math.min(minBatches, width);
            maxBatches = Math.max(maxBatches, width);
            batchSizes[l] = new int[width];
            eligible[l] = width > 1 && width < sizes[l];
            if (eligible[l]) eligibleCount++;
        }
        for (int i = 0; i < n; i++) batchSizes[cellLabel[i]][cellBatch[i]]++;
        int threshold = isoThreshold == null ? minBatches : isoThreshold;
        int[] isolated = new int[labelCount];
        int nIsolated = 0;
        for (int l = 0; l < labelCount; l++) {
            if (batchSizes[l].length <= threshold) isolated[nIsolated++] = l;
        }

        double labelTotal = 0;
        double[] batchScores = new double[labelCount], isolatedScores = new double[nIsolated];
        float[] byLabel = new float[labelCount], byBatch = new float[maxBatches];
        double[] before = new double[labelCount + 1], after = new double[labelCount + 1];
        for (int i = 0; i < n; i++) {
            Arrays.fill(byLabel, 0);
            Arrays.fill(byBatch, 0);
            int own = cellLabel[i];
            for (int j = 0; j < n; j++) {
                float d = distance(coords[i], coords[j]);
                byLabel[cellLabel[j]] += d;
                if (cellLabel[j] == own) byBatch[cellBatch[j]] += d;
            }
            labelTotal += silhouette(byLabel, sizes, own);
            if (eligible[own]) {
                double score = Math.abs(silhouette(byBatch, batchSizes[own], cellBatch[i]));
                batchScores[own] += rescale ? 1.0 - score : score;
            }
            // Sum the complement independently to preserve small distances for dominant labels.
            for (int l = 0; l < labelCount; l++) before[l + 1] = before[l] + byLabel[l];
            for (int l = labelCount - 1; l >= 0; l--) after[l] = after[l + 1] + byLabel[l];
            for (int k = 0; k < nIsolated; k++) {
                int l = isolated[k], count = sizes[l];
                double complement = before[l] + after[l + 1];
                if (own == l) isolatedScores[k] += binaryScore(byLabel[l], count, complement, n - count);
                else isolatedScores[k] += binaryScore(complement, n - count, byLabel[l], count);
            }
        }
        double batchTotal = 0;
        for (int l = 0; l < labelCount; l++) if (eligible[l]) batchTotal += batchScores[l] / sizes[l];
        double isolatedTotal = 0;
        for (double sum : isolatedScores) isolatedTotal += (sum / n + 1) / 2;
        double asw = labelTotal / n;
        return new Silhouettes(rescale ? (asw + 1) / 2 : asw, batchTotal / eligibleCount,
            isolatedTotal / nIsolated, eligibleCount, nIsolated);
    }

    private static float distance(float[] x, float[] y) {
        float sum = 0;
        for (int k = 0; k < x.length; k++) {
            float d = x[k] - y[k];
            sum += d * d;
        }
        return (float) Math.sqrt(sum);
    }

    private static double silhouette(float[] sums, int[] sizes, int own) {
        if (sizes[own] == 1) return 0;
        float nearest = Float.POSITIVE_INFINITY;
        for (int l = 0; l < sizes.length; l++) if (l != own) nearest = Math.min(nearest, sums[l] / sizes[l]);
        return width(sums[own] / (sizes[own] - 1), nearest);
    }

    private static double binaryScore(double ownSum, int ownSize, double otherSum, int otherSize) {
        if (ownSize <= 1 || otherSize == 0) return 0;
        return width((float) (ownSum / (ownSize - 1)), (float) (otherSum / otherSize));
    }

    private static double width(float a, float b) {
        float score = (b - a) / Math.max(a, b);
        return Float.isNaN(score) ? 0 : score;
    }

    /** Largest directed strongly connected component divided by label size, averaged over labels. */
    static double graphConnectivity(int[] offsets, int[] indices, String[] labels) {
        int n = labels.length;
        if (offsets.length != n + 1 || offsets[0] != 0 || offsets[n] != indices.length)
            throw new IllegalArgumentException("Invalid directed graph CSR dimensions");
        Categories cats = Categories.encode(labels);
        int[] lab = cats.codes(), sizes = cats.sizes();
        int[] reversePtr = new int[n + 1];
        for (int r = 0; r < n; r++) {
            if (offsets[r + 1] < offsets[r] || offsets[r + 1] > indices.length)
                throw new IllegalArgumentException("Invalid graph row offsets");
            for (int j = offsets[r]; j < offsets[r + 1]; j++) {
                int col = indices[j];
                if (col < 0 || col >= n) throw new IllegalArgumentException("Invalid graph column");
                if (lab[col] == lab[r]) reversePtr[col + 1]++;
            }
        }
        for (int i = 0; i < n; i++) reversePtr[i + 1] += reversePtr[i];
        int[] reverse = new int[reversePtr[n]], next = reversePtr.clone();
        for (int r = 0; r < n; r++) {
            for (int j = offsets[r]; j < offsets[r + 1]; j++) {
                int col = indices[j];
                if (lab[col] == lab[r]) reverse[next[col]++] = r;
            }
        }
        // First pass records finishing order on the forward graph. Explicit stacks allow long chains.
        boolean[] seen = new boolean[n];
        int[] stack = new int[n], finish = new int[n];
        int finished = 0;
        next = offsets.clone();
        for (int start = 0; start < n; start++) {
            if (seen[start]) continue;
            int depth = 0;
            stack[depth++] = start;
            seen[start] = true;
            while (depth > 0) {
                int node = stack[depth - 1];
                if (next[node] == offsets[node + 1]) {
                    finish[finished++] = node;
                    depth--;
                } else {
                    int to = indices[next[node]++];
                    if (lab[to] == lab[node] && !seen[to]) {
                        seen[to] = true;
                        stack[depth++] = to;
                    }
                }
            }
        }
        Arrays.fill(seen, false);
        int[] largest = new int[sizes.length];
        for (int i = n - 1; i >= 0; i--) {
            int start = finish[i];
            if (seen[start]) continue;
            int depth = 0, size = 0;
            stack[depth++] = start;
            seen[start] = true;
            while (depth > 0) {
                int node = stack[--depth];
                size++;
                for (int j = reversePtr[node]; j < reversePtr[node + 1]; j++) {
                    int to = reverse[j];
                    if (!seen[to]) {
                        seen[to] = true;
                        stack[depth++] = to;
                    }
                }
            }
            largest[lab[start]] = Math.max(largest[lab[start]], size);
        }
        double total = 0;
        for (int l = 0; l < sizes.length; l++) total += (double) largest[l] / sizes[l];
        return total / sizes.length;
    }

    /** Scores a supplied partition independently of how its cluster assignments were fitted. */
    static Agreement clusterAgreement(String[] labels, String[] predicted) {
        if (labels.length != predicted.length) throw new IllegalArgumentException("Partition lengths differ");
        Categories left = Categories.encode(labels), right = Categories.encode(predicted);
        int n = labels.length;
        if (n < 2 || left.sizes.length == 1 && right.sizes.length == 1) return new Agreement(1, 1);
        Map<Long, Integer> cells = new HashMap<>();
        for (int i = 0; i < n; i++) {
            long key = ((long) left.codes[i] << 32) | right.codes[i];
            cells.merge(key, 1, Integer::sum);
        }
        long agreePairs = 0;
        double mutual = 0;
        for (var entry : cells.entrySet()) {
            long key = entry.getKey();
            int frequency = entry.getValue(), a = left.sizes[(int)(key >>> 32)], b = right.sizes[(int)key];
            mutual += (double) frequency / n * Math.log((double)n * frequency / ((double)a * b));
            agreePairs += pairs(frequency);
        }
        long aOnly = 0, bOnly = 0;
        for (int a : left.sizes) aOnly += pairs(a);
        for (int b : right.sizes) bOnly += pairs(b);
        aOnly -= agreePairs;
        bOnly -= agreePairs;
        if (aOnly == 0 && bOnly == 0) return new Agreement(1, 1);
        long neither = pairs(n) - agreePairs - aOnly - bOnly;
        double ari = 2 * ((double)agreePairs * neither - (double)aOnly * bOnly)
                / ((double)(agreePairs + aOnly) * (aOnly + neither)
                   + (double)(agreePairs + bOnly) * (bOnly + neither));
        double normalizer = (entropy(left.sizes, n) + entropy(right.sizes, n)) / 2;
        return new Agreement(Math.max(0, mutual) / normalizer, ari);
    }

    private static long pairs(int n) {
        return ((long)n * (n - 1)) / 2;
    }

    private static double entropy(int[] sizes, int n) {
        double sum = 0;
        for (int k : sizes) {
            double probability = (double)k / n;
            sum -= probability * Math.log(probability);
        }
        return sum;
    }
}
