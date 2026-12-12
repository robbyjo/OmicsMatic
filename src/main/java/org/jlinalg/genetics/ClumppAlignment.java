/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.genetics;

import java.math.BigInteger;
import java.util.Arrays;
import java.util.Objects;
import java.util.Random;
import java.util.stream.IntStream;

/** Aligns replicate individual ancestry Q matrices using the CLUMPP objectives of Jakobsson and Rosenberg (2007). */
public final class ClumppAlignment {
    public enum Method { FULL_SEARCH, GREEDY, LARGE_K_GREEDY }
    public enum Metric { G, G_PRIME }

    /** permutations[r][k] is the input column of run r used for consensus column k. Indices are zero-based. */
    public record Result(int[][] permutations, double[][] consensus, double[][] pairwise, double score,
                         int[] runOrder, long ordersTested, long alignmentsTested, double[][][] aligned, long rowsOutsideTolerance) {}

    private final double[][][] normalized;
    private final int runs, individuals, clusters;
    private final Metric metric;
    // Upper triangular by run; each entry holds the row-major K x K table of squared column distances.
    private final double[][][] distances;
    private final int[] weights;
    private final double[] norm;
    private final double[][] columnNorm;
    private final double primeDenominator;
    private long rowsOutsideTolerance, ordersTested, completeAlignments;
    private double bestScore = Double.NEGATIVE_INFINITY;
    private int[][] best;
    private int[] bestOrder;

    private ClumppAlignment(double[][][] data, Metric metric, int[] populationSizes, Method method, boolean allOrders) {
        this.metric = Objects.requireNonNull(metric, "Specify a similarity metric");
        if (data == null || data.length < 2) throw new IllegalArgumentException("Supply at least two Q matrices");
        runs = data.length;
        if (data[0] == null || data[0].length == 0 || data[0][0] == null || data[0][0].length == 0) {
            throw new IllegalArgumentException("Q matrices need at least one individual and one cluster");
        }
        individuals = data[0].length;
        clusters = data[0][0].length;
        if (method == Method.FULL_SEARCH) checkSearchCount(clusters, runs - 1, "FullSearch (K!)^(R-1)");
        if (method == Method.GREEDY) checkSearchCount(clusters, 1, "Greedy K! candidate permutations");
        if (allOrders) checkSearchCount(runs, 1, "All R! input orders");
        if (populationSizes != null && populationSizes.length != individuals) {
            throw new IllegalArgumentException("Population weights must have one entry per Q row");
        }
        weights = new int[individuals];
        long totalWeight = 0;
        for (int i = 0; i < individuals; i++) {
            int weight = populationSizes == null ? 1 : populationSizes[i];
            if (weight <= 0) throw new IllegalArgumentException("Population weights must be positive integers");
            weights[i] = weight;
            totalWeight += weight;
        }
        primeDenominator = Math.sqrt(2.0 * totalWeight);
        normalized = new double[runs][individuals][clusters];
        norm = new double[runs];
        columnNorm = new double[runs][clusters];
        for (int r = 0; r < runs; r++) normalize(data[r], r);
        distances = new double[runs][runs][];
        for (int a = 0; a < runs; a++) {
            for (int b = a + 1; b < runs; b++) distances[a][b] = columnDistances(a, b);
        }
    }

    /**
     * In greedy modes zero repeats tests all run orders. A positive count tests the given order first
     * and then seeded shuffled orders. FullSearch enumerates all cluster permutations with run 0 fixed.
     */
    public static Result align(double[][][] data, Method method, Metric metric, int repeats, long seed) {
        return align(data, method, metric, repeats, seed, null);
    }

    /** Population mode gives a Q row weight equal to its number of individuals. */
    public static Result align(double[][][] data, Method method, Metric metric, int repeats, long seed, int[] populationSizes) {
        Objects.requireNonNull(method, "Specify an alignment method");
        if (repeats < 0) throw new IllegalArgumentException("The number of run orders must be nonnegative");
        var search = new ClumppAlignment(data, metric, populationSizes, method, method != Method.FULL_SEARCH && repeats == 0);
        int[] order = identity(search.runs);
        if (method == Method.FULL_SEARCH) {
            search.fullSearch(order);
        } else if (repeats == 0) {
            do search.greedy(order, method); while (nextPermutation(order));
        } else {
            Random random = new Random(seed);
            for (int i = 0; i < repeats; i++) {
                if (i > 0) {
                    for (int j = order.length - 1; j > 0; j--) swap(order, j, random.nextInt(j + 1));
                }
                search.greedy(order, method);
            }
        }
        return search.result();
    }

    /** Tests the supplied run orders exactly. This permits comparison using the same order list in other programs. */
    public static Result align(double[][][] data, Method method, Metric metric, int[][] orders) {
        return align(data, method, metric, orders, null);
    }

    /** Population-weighted alignment with explicit input orders for the greedy methods. */
    public static Result align(double[][][] data, Method method, Metric metric, int[][] orders, int[] populationSizes) {
        Objects.requireNonNull(method, "Specify an alignment method");
        if (method == Method.FULL_SEARCH) throw new IllegalArgumentException("FullSearch always fixes the first run");
        if (orders == null || orders.length == 0) throw new IllegalArgumentException("Supply at least one run order");
        var search = new ClumppAlignment(data, metric, populationSizes, method, false);
        for (int[] order : orders) {
            if (order == null || order.length != search.runs) throw new IllegalArgumentException("Run order has the wrong length");
            boolean[] used = new boolean[search.runs];
            for (int run : order) {
                if (run < 0 || run >= search.runs || used[run]) throw new IllegalArgumentException("Invalid run order");
                used[run] = true;
            }
            search.greedy(order, method);
        }
        return search.result();
    }

    private static void checkSearchCount(int elements, int power, String operation) {
        long count = 1;
        try {
            long factorial = 1;
            for (int n = 2; n <= elements; n++) factorial = Math.multiplyExact(factorial, n);
            if (factorial == 1) return;
            for (int repeat = 0; repeat < power; repeat++) count = Math.multiplyExact(count, factorial);
        } catch (ArithmeticException overflow) {
            throw new IllegalArgumentException(operation + " exceeds the maximum representable search count. Choose large-k-greedy with a finite number of run orders");
        }
    }

    public static BigInteger fullSearchAlignments(int runs, int clusters) {
        if (runs < 2 || clusters < 1) throw new IllegalArgumentException("Require R >= 2 and K >= 1");
        BigInteger permutations = BigInteger.ONE;
        for (int k = 2; k <= clusters; k++) permutations = permutations.multiply(BigInteger.valueOf(k));
        return permutations.pow(runs - 1);
    }

    private void normalize(double[][] input, int run) {
        if (input == null || input.length != individuals) throw new IllegalArgumentException("Individual counts differ between runs");
        double uniform = 1.0 / clusters;
        for (int row = 0; row < individuals; row++) {
            double[] original = input[row];
            if (original == null || original.length != clusters) throw new IllegalArgumentException("Q matrices have different cluster counts");
            double total = 0;
            boolean uniformRow = true;
            for (double q : original) {
                if (!Double.isFinite(q) || q < 0 || q > 1) throw new IllegalArgumentException("Q entries must be finite and in [0,1]");
                total += q;
                uniformRow &= q == original[0];
            }
            if (total == 0) throw new IllegalArgumentException("Q row has zero total at run " + (run + 1) + ", row " + (row + 1));
            if (total < 0.98 || total > 1.02) rowsOutsideTolerance++;
            for (int k = 0; k < clusters; k++) {
                double q = uniformRow ? uniform : original[k] / total;
                normalized[run][row][k] = q;
                double centered = q - uniform;
                columnNorm[run][k] += weights[row] * centered * centered;
            }
        }
        double sum = 0;
        for (int k = 0; k < clusters; k++) {
            sum += columnNorm[run][k];
            columnNorm[run][k] = Math.sqrt(columnNorm[run][k]);
        }
        norm[run] = Math.sqrt(sum);
        if (metric == Metric.G && norm[run] == 0) {
            throw new IllegalArgumentException("G is undefined for uniform Q in run " + (run + 1) + ". Choose g-prime");
        }
    }

    private double[] columnDistances(int a, int b) {
        double[] result = new double[Math.multiplyExact(clusters, clusters)];
        for (int i = 0; i < individuals; i++) {
            double[] left = normalized[a][i], right = normalized[b][i];
            for (int x = 0; x < clusters; x++) {
                int offset = x * clusters;
                for (int y = 0; y < clusters; y++) {
                    double difference = left[x] - right[y];
                    result[offset + y] += weights[i] * difference * difference;
                }
            }
        }
        return result;
    }

    private double distance(int a, int x, int b, int y) {
        return a < b ? distances[a][b][x * clusters + y] : distances[b][a][y * clusters + x];
    }

    private double pairScore(int a, int[] pa, int b, int[] pb) {
        double squared = 0;
        for (int k = 0; k < clusters; k++) squared += distance(a, pa[k], b, pb[k]);
        double denominator = metric == Metric.G_PRIME ? primeDenominator : Math.sqrt(norm[a] * norm[b]);
        return 1.0 - Math.sqrt(squared) / denominator;
    }

    private void fullSearch(int[] order) {
        ordersTested = 1;
        int[][] permutations = new int[runs][];
        permutations[0] = identity(clusters);
        if (clusters == 1) {
            for (int run = 1; run < runs; run++) permutations[run] = identity(1);
            consider(permutations, order);
        } else {
            enumerate(permutations, order, 1);
        }
    }

    private void enumerate(int[][] permutations, int[] order, int position) {
        int[] candidate = identity(clusters);
        permutations[position] = candidate;
        do {
            if (position + 1 == runs) consider(permutations, order);
            else enumerate(permutations, order, position + 1);
        } while (nextPermutation(candidate));
    }

    private void greedy(int[] order, Method method) {
        ordersTested = Math.incrementExact(ordersTested);
        int[][] permutations = new int[runs][];
        permutations[order[0]] = identity(clusters);
        for (int pos = 1; pos < runs; pos++) {
            permutations[order[pos]] = method == Method.GREEDY
                    ? bestPermutation(order, permutations, pos) : matchColumns(order, permutations, pos);
        }
        consider(permutations, order);
    }

    private int[] bestPermutation(int[] order, int[][] permutations, int pos) {
        int[] candidate = identity(clusters), selected = null;
        double maximum = Double.NEGATIVE_INFINITY;
        do {
            double sum = 0;
            for (int j = 0; j < pos; j++) sum += pairScore(order[j], permutations[order[j]], order[pos], candidate);
            if (sum > maximum) {
                maximum = sum;
                selected = candidate.clone();
            }
        } while (nextPermutation(candidate));
        return selected;
    }

    private int[] matchColumns(int[] order, int[][] permutations, int pos) {
        int target = order[pos];
        int[] selected = new int[clusters];
        boolean[] used = new boolean[clusters];
        // Version 1.1.2 visits anchors in input order. The same column ranking is used for both final metrics.
        for (int x = 0; x < clusters; x++) {
            int winner = -1;
            double lowest = Double.POSITIVE_INFINITY;
            for (int y = 0; y < clusters; y++) {
                if (used[y]) continue;
                double cost = 0;
                for (int j = 0; j < pos; j++) {
                    int prior = order[j];
                    cost += Math.sqrt(distance(prior, permutations[prior][x], target, y));
                }
                cost /= Math.sqrt(columnNorm[target][y]);
                if (cost < lowest) {
                    lowest = cost;
                    winner = y;
                }
            }
            if (winner < 0) {
                throw new IllegalArgumentException("LargeKGreedy column matching is undefined for the remaining uniform-baseline columns. Choose greedy or full-search with g-prime");
            }
            selected[x] = winner;
            used[winner] = true;
        }
        return selected;
    }

    private void consider(int[][] permutations, int[] order) {
        completeAlignments++;
        double sum = 0;
        for (int a = 0; a < runs; a++) {
            for (int b = a + 1; b < runs; b++) sum += pairScore(a, permutations[a], b, permutations[b]);
        }
        double score = sum / (runs * (runs - 1.0) / 2.0);
        if (score > bestScore) {
            bestScore = score;
            bestOrder = order.clone();
            // Reanchor an order-specific answer to the first input matrix for consistent output.
            best = new int[runs][clusters];
            for (int run = 0; run < runs; run++) {
                for (int k = 0; k < clusters; k++) best[run][permutations[0][k]] = permutations[run][k];
            }
        }
    }

    private Result result() {
        double[][][] aligned = new double[runs][individuals][clusters];
        double[][] mean = new double[individuals][clusters], pairwise = new double[runs][runs];
        for (int run = 0; run < runs; run++) {
            for (int row = 0; row < individuals; row++) {
                for (int k = 0; k < clusters; k++) {
                    double q = normalized[run][row][best[run][k]];
                    aligned[run][row][k] = q;
                    mean[row][k] += q;
                }
            }
            pairwise[run][run] = 1.0;
            for (int previous = 0; previous < run; previous++) {
                double g = pairScore(previous, best[previous], run, best[run]);
                pairwise[previous][run] = g;
                pairwise[run][previous] = g;
            }
        }
        for (double[] row : mean) for (int k = 0; k < clusters; k++) row[k] /= runs;
        return new Result(best, mean, pairwise, bestScore, bestOrder, ordersTested, completeAlignments, aligned, rowsOutsideTolerance);
    }

    private static int[] identity(int length) {
        return IntStream.range(0, length).toArray();
    }

    private static boolean nextPermutation(int[] values) {
        int i = values.length - 2;
        while (i >= 0 && values[i] >= values[i + 1]) i--;
        if (i < 0) return false;
        int j = values.length - 1;
        while (values[j] <= values[i]) j--;
        swap(values, i, j);
        for (int left = i + 1, right = values.length - 1; left < right; left++, right--) swap(values, left, right);
        return true;
    }

    private static void swap(int[] values, int i, int j) {
        int tmp = values[i];
        values[i] = values[j];
        values[j] = tmp;
    }
}
