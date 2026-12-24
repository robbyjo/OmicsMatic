/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Arrays;
import org.jlinalg.stats.NumpyRandomState;

/**
 * Double-precision initial centers for harmonypy 0.0.10. The reference is
 * scikit-learn 1.3.2 dense KMeans, with ten greedy k-means++ starts and
 * up to 25 Lloyd steps each. Rows are cells. Harmony normalizes the result.
 */
final class HarmonyKmeans {
    private HarmonyKmeans() {}

    static double[][] fit(double[][] normalized, int k, int seed) {
        if (normalized == null || k < 1 || k > normalized.length ||
                normalized[0] == null || normalized[0].length == 0)
            throw new IllegalArgumentException("Harmony needs a component matrix and 1..N clusters");
        int n = normalized.length, p = normalized[0].length;
        double[] mean = new double[p];
        for (double[] row : normalized) {
            if (row == null || row.length != p)
                throw new IllegalArgumentException("Inconsistent Harmony component counts");
            for (int j = 0; j < p; j++) {
                if (!Double.isFinite(row[j]))
                    throw new IllegalArgumentException("Nonfinite Harmony component");
                mean[j] += row[j];
            }
        }
        for (int j = 0; j < p; j++) mean[j] /= n;
        double[][] x = new double[n][p];
        double total = 0;
        for (int i = 0; i < n; i++) {
            for (int j = 0; j < p; j++) x[i][j] = normalized[i][j] - mean[j];
            total += dot(x[i], x[i]);
        }
        double tolerance = total / n / p * 1e-4;
        // sklearn owns this stream. Harmony's later block permutations use a
        // separate stream initialized with the same integer.
        NumpyRandomState rng = new NumpyRandomState(seed);
        double[][] best = null;
        int[] bestLabels = null;
        double bestInertia = Double.POSITIVE_INFINITY;
        double[] closest = new double[n], cumulative = new double[n];
        for (int run = 0; run < 10; run++) {
            double[][] centers = initialize(x, k, rng, closest, cumulative);
            int[] labels = new int[n];
            Arrays.fill(labels, -1);
            for (int iteration = 0; iteration < 25; iteration++) {
                boolean same = assign(x, centers, labels);
                double[][] sums = new double[k][p];
                int[] counts = new int[k];
                for (int i = 0; i < n; i++) {
                    int group = labels[i];
                    counts[group]++;
                    for (int j = 0; j < p; j++) sums[group][j] += x[i][j];
                }
                relocate(x, centers, labels, counts, sums);
                double movement = 0;
                for (int g = 0; g < k; g++) {
                    if (counts[g] == 0) throw degenerate();
                    double scale = 1.0 / counts[g];
                    for (int j = 0; j < p; j++) sums[g][j] *= scale;
                    movement += squared(centers[g], sums[g]);
                }
                centers = sums;
                if (same) break;
                if (movement <= tolerance || iteration == 24) {
                    assign(x, centers, labels);
                    break;
                }
            }
            double inertia = 0;
            for (int i = 0; i < n; i++) inertia += squared(x[i], centers[labels[i]]);
            if (!Double.isFinite(inertia)) throw degenerate();
            // A permutation of an earlier partition keeps the original order
            // even when rounding differences give slightly smaller inertia.
            if (best == null || (inertia < bestInertia && !equivalent(labels, bestLabels, k))) {
                best = centers;
                bestLabels = labels;
                bestInertia = inertia;
            }
        }
        boolean[] occupied = new boolean[k];
        for (int label : bestLabels) occupied[label] = true;
        for (int g = 0; g < k; g++) {
            if (!occupied[g]) throw degenerate();
            for (int j = 0; j < p; j++) best[g][j] += mean[j];
            if (!(dot(best[g], best[g]) > 0)) throw degenerate();
        }
        return best;
    }

    private static double[][] initialize(double[][] x, int k, NumpyRandomState rng,
                                         double[] closest, double[] cumulative) {
        int n = x.length;
        double[][] centers = new double[k][];
        // RandomState.choice with explicit equal probabilities uses a 53-bit
        // uniform and a normalized cumulative distribution, not randint.
        double step = 1.0 / n, sum = 0;
        for (int i = 0; i < n; i++) cumulative[i] = sum += step;
        double draw = rng.uniform();
        int first = 0;
        while (first < n - 1 && cumulative[first] / sum <= draw) first++;
        centers[0] = x[first];
        Arrays.fill(closest, Double.POSITIVE_INFINITY);
        int trials = 2 + (int) Math.log(k);
        for (int g = 1; g < k; g++) {
            sum = 0;
            for (int i = 0; i < n; i++) {
                closest[i] = Math.min(closest[i], squared(x[i], centers[g - 1]));
                cumulative[i] = sum += closest[i];
            }
            if (!(sum > 0) || !Double.isFinite(sum)) throw degenerate();
            double lowest = Double.POSITIVE_INFINITY;
            for (int t = 0; t < trials; t++) {
                double target = rng.uniform() * sum;
                int lo = 0, hi = n - 1;
                while (lo < hi) {
                    int mid = (lo + hi) >>> 1;
                    if (cumulative[mid] < target) lo = mid + 1;
                    else hi = mid;
                }
                double cost = 0;
                for (int i = 0; i < n; i++) cost += Math.min(closest[i], squared(x[i], x[lo]));
                if (cost < lowest) {
                    lowest = cost;
                    centers[g] = x[lo];
                }
            }
        }
        return centers;
    }

    private static boolean assign(double[][] x, double[][] centers, int[] labels) {
        double[] norm = new double[centers.length];
        for (int g = 0; g < centers.length; g++) norm[g] = dot(centers[g], centers[g]);
        boolean same = true;
        for (int i = 0; i < x.length; i++) {
            int group = 0;
            double minimum = Double.POSITIVE_INFINITY;
            for (int g = 0; g < centers.length; g++) {
                double d = norm[g] - 2 * dot(x[i], centers[g]);
                if (d < minimum) {
                    minimum = d;
                    group = g;
                }
            }
            if (labels[i] != group) same = false;
            labels[i] = group;
        }
        return same;
    }

    private static void relocate(double[][] x, double[][] centers, int[] labels,
                                 int[] counts, double[][] sums) {
        double[] distances = null;
        for (int g = 0; g < counts.length; g++) {
            if (counts[g] != 0) continue;
            if (distances == null) {
                distances = new double[x.length];
                for (int i = 0; i < x.length; i++)
                    distances[i] = squared(x[i], centers[labels[i]]);
            }
            int far = 0;
            for (int i = 1; i < x.length; i++) if (distances[i] > distances[far]) far = i;
            if (!(distances[far] > 0)) throw degenerate();
            distances[far] = -1;
            int old = labels[far];
            counts[old]--;
            counts[g] = 1;
            for (int j = 0; j < x[far].length; j++) {
                sums[old][j] -= x[far][j];
                sums[g][j] = x[far][j];
            }
        }
    }

    private static boolean equivalent(int[] a, int[] b, int k) {
        int[] mapping = new int[k];
        Arrays.fill(mapping, -1);
        for (int i = 0; i < a.length; i++) {
            if (mapping[a[i]] < 0) mapping[a[i]] = b[i];
            else if (mapping[a[i]] != b[i]) return false;
        }
        return true;
    }

    private static double squared(double[] a, double[] b) {
        double sum = 0;
        for (int j = 0; j < a.length; j++) {
            double d = a[j] - b[j];
            sum += d * d;
        }
        return sum;
    }

    private static double dot(double[] a, double[] b) {
        double sum = 0;
        for (int j = 0; j < a.length; j++) sum += a[j] * b[j];
        return sum;
    }

    private static IllegalArgumentException degenerate() {
        return new IllegalArgumentException("Degenerate Harmony centers. Check duplicate or zero PCs and reduce --clusters");
    }
}
